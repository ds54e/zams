use super::*;
use crate::rc::slice::Extraction;
use input::{Dump, Point, TimingPath};
use measure::{Bench, Probe, Trial};

pub struct Design<'a> {
    pub dump: &'a Dump,
    pub fanin: BTreeMap<&'a str, Vec<&'a str>>,
    pub rc: Extraction,
    pub ports: BTreeMap<String, Vec<String>>,
    pub bench: Bench,
}

// The dump has pin directions but no off-path timing arcs. Conservatively
// associate every output with all inputs of the same combinational instance.
pub fn combinational_fanin(dump: &Dump) -> Result<BTreeMap<&str, Vec<&str>>> {
    let mut cells = BTreeMap::new();
    let mut fanin = BTreeMap::new();
    for pin in dump.pins.values() {
        if pin.cell.is_empty() || dump.launch_data.contains_key(&pin.cell) {
            // A known port or register driver ends a cone. An absent
            // driver is missing evidence, not a static input.
            if pin.driver {
                fanin.entry(pin.net.as_str()).or_insert_with(Vec::new);
            }
            continue;
        }
        let (inst, _) = pin.name.rsplit_once('/').ok_or("expected instance pin")?;
        let (inputs, outputs) = cells
            .entry(inst)
            .or_insert_with(|| (Vec::new(), Vec::new()));
        let nets = if pin.driver { outputs } else { inputs };
        nets.push(pin.net.as_str());
    }
    for (inputs, outputs) in cells.into_values() {
        for net in outputs {
            fanin
                .entry(net)
                .or_insert_with(Vec::new)
                .extend_from_slice(&inputs);
        }
    }
    Ok(fanin)
}

pub fn subckts(text: &str) -> Result<BTreeMap<String, Vec<String>>> {
    let mut result = BTreeMap::new();
    let mut current = None;
    for line in text.lines() {
        let mut words = line.split_whitespace();
        let Some(first) = words.next() else { continue };
        if first.eq_ignore_ascii_case(".subckt") {
            let name = words
                .next()
                .ok_or("missing subckt name")?
                .to_ascii_lowercase();
            if result.insert(name.clone(), Vec::new()).is_some() {
                return Err(format!("duplicate subckt {name}").into());
            }
            current = Some(name);
        } else if first != "+" {
            current = None;
        }
        if let Some(name) = &current {
            for word in words {
                if word.contains('=')
                    || word.eq_ignore_ascii_case("params:")
                    || word.starts_with(['$', ';'])
                {
                    current = None;
                    break;
                }
                result.get_mut(name).unwrap().push(word.to_owned());
            }
        }
    }
    Ok(result)
}

type Vector = BTreeMap<String, bool>;
struct Cell {
    name: String,
    ports: Vec<String>,
    sides: Vec<String>,
    data: bool,
    index: usize,
}
impl Cell {
    fn stamp(&self, input: &str, output: &str, vector: &Vector) -> String {
        let nodes = self
            .ports
            .iter()
            .map(|port| match port.as_str() {
                "@in" => input,
                "@out" => output,
                "@data" => "data",
                "@vdd" => "vdd",
                "@gnd" => "0",
                _ if port.starts_with("@unused") => port,
                _ if vector[port] => "vdd",
                _ => "0",
            })
            .collect::<Vec<_>>()
            .join(" ");
        format!("X{} {nodes} {}\n", self.index, self.name)
    }
}

struct Aggressor {
    net: String,
    node: String,
    windows: Vec<Window>,
}
const SCAN_RESOLUTION: f64 = 0.25e-12;
struct Window {
    rise: bool,
    width: f64,
    lo: f64,
    hi: f64,
    // STA bounds apply to the driver as a whole. Each artificial
    // interval belongs to one victim stage.
    victim: Option<usize>,
    seeds: Vec<f64>,
}
impl Window {
    fn json(&self, net: &str, offset: f64) -> String {
        let edge = if self.rise { "rise" } else { "fall" };
        format!(
            r#"{{"net":{},"edge":"{edge}","window":"{}","min":{:e},"max":{:e},"offset":{offset:e}}}"#,
            q(net),
            if self.victim.is_some() {
                "unbounded"
            } else {
                "bounded"
            },
            self.lo,
            self.hi
        )
    }
}

struct Stage {
    pub start: usize,
    pub driver: usize,
    pub end: usize,
    cell: Option<Cell>,
}
pub struct PathCircuit<'a> {
    pub design: &'a Design<'a>,
    pub path: &'a TimingPath,
    stages: Vec<Stage>,
    nets: BTreeSet<String>,
    neighbours: BTreeMap<String, BTreeSet<String>>,
    pub probes: Vec<Probe>,
}

impl Design<'_> {
    fn cone<'a>(&'a self, mut pending: Vec<&'a str>) -> Result<BTreeSet<&'a str>> {
        let mut seen = BTreeSet::new();
        while let Some(net) = pending.pop() {
            if seen.insert(net) {
                let inputs = self
                    .fanin
                    .get(net)
                    .ok_or_else(|| format!("no driver for {net}"))?;
                pending.extend_from_slice(inputs);
            }
        }
        Ok(seen)
    }

    fn cell(&self, i: usize, a: &Point, b: &Point) -> Result<Cell> {
        let (inst, input, output) = a.cell_arc(b)?;
        let formals = self
            .ports
            .get(&a.cell.to_ascii_lowercase())
            .ok_or_else(|| format!("no SPICE subckt for {}", a.cell))?;
        let data = self.dump.launch_data.get(&a.cell);
        let mut sides = Vec::new();
        let mut ports = Vec::new();
        let mut seen = BTreeSet::new();
        for formal in formals {
            let lower = formal.to_ascii_lowercase();
            if !seen.insert(lower.clone()) {
                return Err("duplicate formal port".into());
            }
            let role = if formal.eq_ignore_ascii_case(input) {
                "@in".into()
            } else if formal.eq_ignore_ascii_case(output) {
                "@out".into()
            } else if data.is_some_and(|d| d.eq_ignore_ascii_case(formal)) {
                // D is sampled before launch, even when its cone feeds back from Q.
                "@data".into()
            } else if matches!(
                lower.as_str(),
                "vdd" | "vcc" | "vpwr" | "vpb" | "vdd!" | "vddio" | "vddcore"
            ) {
                "@vdd".into()
            } else if matches!(
                lower.as_str(),
                "vss" | "gnd" | "vgnd" | "vnb" | "vss!" | "vssio"
            ) {
                "@gnd".into()
            } else {
                // Preserve the STA instance path and fold only the SPICE pin.
                let prefix = format!("{inst}/");
                let (_, pin) = self
                    .dump
                    .pins
                    .range(prefix.clone()..)
                    .take_while(|(name, _)| name.starts_with(&prefix))
                    .find(|(name, _)| name[prefix.len()..].eq_ignore_ascii_case(formal))
                    .ok_or_else(|| format!("unmapped formal {prefix}{formal}"))?;
                if pin.driver {
                    format!("@unused{i}_{}", ports.len())
                } else {
                    sides.push(pin.net.clone());
                    pin.net.clone()
                }
            };
            ports.push(role);
        }
        for required in ["@in", "@out"].into_iter().chain(data.map(|_| "@data")) {
            if !ports.iter().any(|p| p == required) {
                return Err(format!("missing formal {required}").into());
            }
        }
        if data.is_some() && i != 0 {
            return Err("sequential cell inside data path".into());
        }
        Ok(Cell {
            name: a.cell.clone(),
            ports,
            sides,
            data: data.is_some(),
            index: i,
        })
    }
}
impl<'a> PathCircuit<'a> {
    pub fn new(design: &'a Design<'a>, path: &'a TimingPath) -> Result<Self> {
        let d = design.dump;
        let pts = &path.points;
        if pts.len() < 2 || pts.last().unwrap().pin != path.endpoint {
            return Err("incomplete path".into());
        }
        let mut probes = Vec::new();
        for p in pts {
            let pin = d
                .pins
                .get(&p.pin)
                .ok_or_else(|| format!("unknown pin {}", p.pin))?;
            if pin.cell != p.cell || pin.net != p.net {
                return Err(format!("pin map mismatch at {}", p.pin).into());
            }
            let node = design.rc.terminal(&p.pin, &p.net)?;
            let kind = if pin.driver && !p.cell.is_empty() {
                "output"
            } else {
                "input"
            };
            probes.push(Probe {
                node,
                rise: p.rise,
                level: d.threshold(kind, p.rise) * d.vdd(),
            });
        }
        let mut stages = Vec::new();
        let mut nets = BTreeSet::new();
        let mut start = 0;
        while start + 1 < pts.len() {
            let driver = start + usize::from(!d.pins[&pts[start].pin].driver);
            let end = driver + 1;
            if end >= pts.len()
                || !d.pins[&pts[driver].pin].driver
                || d.pins[&pts[end].pin].driver
                || pts[driver].net != pts[end].net
                || pts[driver].rise != pts[end].rise
                || !nets.insert(pts[driver].net.clone())
            {
                return Err("invalid driver/receiver sequence".into());
            }
            design.rc.connected(&pts[driver].pin, &pts[end].pin)?;
            let cell = if start == driver {
                None
            } else {
                Some(design.cell(start, &pts[start], &pts[driver])?)
            };
            stages.push(Stage {
                start,
                driver,
                end,
                cell,
            });
            start = end;
        }
        if !pts[0].cell.is_empty() && !stages[0].cell.as_ref().is_some_and(|c| c.data) {
            return Err("launch flop needs launch_data mapping".into());
        }
        Ok(Self {
            design,
            path,
            stages,
            neighbours: design.rc.neighbours(&nets),
            nets,
            probes,
        })
    }

    fn check_sides(&self) -> Result<()> {
        let mut pending = Vec::new();
        for cell in self.stages.iter().filter_map(|s| s.cell.as_ref()) {
            if cell.sides.len() > 12 {
                return Err("unsupported side-input fanin or reconvergence".into());
            }
            pending.extend(cell.sides.iter().map(String::as_str));
        }
        if pending.is_empty() {
            return Ok(());
        }
        let launch = &self.path.points[0];
        let mut switching = self.design.cone(vec![&launch.net])?;
        // All outputs of this register can switch on the same edge. Stop
        // at the register boundary, including on branches off the CK cone.
        if !launch.cell.is_empty() {
            let (inst, _, _) = launch.cell_arc(&self.path.points[self.stages[0].driver])?;
            for pin in self.design.dump.pins.values() {
                if pin.driver
                    && pin
                        .name
                        .rsplit_once('/')
                        .is_some_and(|(name, _)| name == inst)
                {
                    switching.insert(&pin.net);
                }
            }
        }
        for net in self.design.cone(pending)? {
            if self.nets.contains(net) || switching.contains(net) {
                return Err(
                    format!("unsupported side-input fanin or reconvergence on {net}").into(),
                );
            }
            if self.neighbours.contains_key(net) {
                return Err(format!("unsupported side-input aggressor on {net}").into());
            }
        }
        Ok(())
    }

    fn vectors(&self) -> Result<Vec<Vector>> {
        self.check_sides()?;
        let d = self.design.dump;
        let mut vectors = vec![Vector::new()];
        for stage in &self.stages {
            let Some(cell) = &stage.cell else { continue };
            let a = &self.path.points[stage.start];
            let b = &self.path.points[stage.driver];
            let mut valid = Vec::new();
            for mask in 0..1usize << cell.sides.len() {
                let local: Vector = cell
                    .sides
                    .iter()
                    .enumerate()
                    .map(|(i, k)| (k.clone(), mask & (1 << i) != 0))
                    .collect();
                // A flop needs sequential stimulus. Its Q transition is
                // checked after the priming cycle in the full transient.
                let mut ok = true;
                if !cell.data {
                    for after in [false, true] {
                        let input = if a.rise == after { "vdd" } else { "0" };
                        let y = self.design.bench.op(&cell.stamp(input, "out", &local))?;
                        let high = y > d.threshold("output", b.rise) * d.vdd();
                        ok &= high == (b.rise == after);
                    }
                }
                if ok {
                    for prior in &vectors {
                        if local
                            .iter()
                            .all(|(k, v)| prior.get(k).is_none_or(|old| old == v))
                        {
                            let mut next = prior.clone();
                            next.extend(local.clone());
                            valid.push(next);
                            if valid.len() > 4096 {
                                return Err("too many sensitizing vectors".into());
                            }
                        }
                    }
                }
            }
            if valid.is_empty() {
                return Err(format!("no sensitizing vector for {}", a.pin).into());
            }
            vectors = valid;
        }
        Ok(vectors)
    }

    fn ramp_lead(&self, rise: bool, width: f64) -> f64 {
        let threshold = self.design.dump.threshold("input", rise);
        width * if rise { threshold } else { 1. - threshold }
    }

    fn source(&self, node: &str, rise: bool, width: f64, at: f64, prime: bool) -> Result<String> {
        let d = self.design.dump;
        if width <= 0. || !width.is_finite() {
            return Err("missing STA slew".into());
        }
        let t = at - self.ramp_lead(rise, width);
        if t <= 0. || t + width >= self.design.bench.stop {
            return Err("transition outside transient".into());
        }
        let (a, b) = if rise { (0., d.vdd()) } else { (d.vdd(), 0.) };
        let cycle = if prime {
            if 5. * width >= t {
                return Err("insufficient priming time".into());
            }
            format!(
                " {:e} {a} {:e} {b} {:e} {b} {:e} {a}",
                t * 0.2,
                t * 0.2 + width,
                t * 0.45,
                t * 0.45 + width
            )
        } else {
            String::new()
        };
        Ok(format!(
            "V{node} {node} 0 PWL(0 {a}{cycle} {t:e} {a} {:e} {b})\n",
            t + width
        ))
    }

    fn drive(&self, stage: &Stage) -> Result<String> {
        let p = &self.path.points[stage.start];
        let launch = self.design.bench.launch;
        let prime = stage.cell.as_ref().is_some_and(|c| c.data);
        let width = self.design.dump.ramp(p.slew, p.rise);
        let mut cards =
            self.source(&self.probes[stage.start].node, p.rise, width, launch, prime)?;
        if prime {
            cards += &self.source(
                "data",
                self.path.points[stage.driver].rise,
                width,
                launch * 0.66,
                false,
            )?;
        }
        Ok(cards)
    }
    fn wires(&self, nets: &BTreeSet<String>, isolated: bool) -> Result<String> {
        let mut cards = self.design.rc.spice(nets)?;
        for (i, pin) in self.design.dump.pins.values().enumerate() {
            if !nets.contains(&pin.net) || pin.driver || pin.cap == 0. {
                continue;
            }
            // Inputs of instantiated receivers already have transistor charge.
            if !isolated
                && self
                    .stages
                    .iter()
                    .any(|s| self.path.points[s.start].pin == pin.name)
            {
                continue;
            }
            let node = self.design.rc.terminal(&pin.name, &pin.net)?;
            writeln!(cards, "Cload{i} {node} 0 {:e}", pin.cap)?;
        }
        Ok(cards)
    }
    fn stamp(&self, s: &Stage, vector: &Vector) -> String {
        s.cell
            .as_ref()
            .map(|c| {
                c.stamp(
                    &self.probes[s.start].node,
                    &self.probes[s.driver].node,
                    vector,
                )
            })
            .unwrap_or_default()
    }

    pub fn quiet(&self) -> Result<(Vector, Trial)> {
        let base = self.drive(&self.stages[0])? + &self.wires(&self.nets, false)?;
        let mut best: Option<(Vector, Trial)> = None;
        for v in self.vectors()? {
            let mut cards = base.clone();
            for s in &self.stages {
                cards += &self.stamp(s, &v);
            }
            let trial = self.design.bench.run(&cards, &self.probes)?;
            if best
                .as_ref()
                .is_none_or(|(_, old)| self.better(trial.delay(), old.delay()))
            {
                best = Some((v, trial));
            }
        }
        best.ok_or_else(|| "no valid sensitizing vector".into())
    }
    fn better(&self, a: f64, b: f64) -> bool {
        if self.design.dump.setup {
            a > b
        } else {
            a < b
        }
    }

    fn windows(
        &self,
        pin: &input::Pin,
        victims: &BTreeSet<String>,
        quiet: &Trial,
    ) -> Result<Vec<Window>> {
        let d = self.design.dump;
        let mut transitions = Vec::new();
        let mut edges = BTreeSet::new();
        for (i, stage) in self.stages.iter().enumerate() {
            let point = &self.path.points[stage.driver];
            if victims.contains(&point.net) {
                let crossings = [stage.driver, stage.end].map(|j| quiet.times[j] - quiet.times[0]);
                transitions.push((i, crossings));
                edges.insert(point.rise ^ d.setup);
            }
        }
        // A shared driver has just one physical edge. Either polarity may
        // dominate the endpoint, even if the first coupling is very small.
        if victims.len() > 1 {
            edges.extend([false, true]);
        }
        let mut windows = Vec::new();
        for rise in edges {
            let window = &pin.windows[usize::from(rise)];
            let width = d.ramp(*window.first().ok_or("missing aggressor slew")?, rise);
            match window.as_slice() {
                [_, a, b] if a <= b => {
                    let lo = *a - self.path.window_origin;
                    let hi = *b - self.path.window_origin;
                    windows.push(Window {
                        rise,
                        width,
                        lo,
                        hi,
                        victim: None,
                        seeds: transitions
                            .iter()
                            .flat_map(|&(_, times)| times.map(|t| t.clamp(lo, hi)))
                            .collect(),
                    });
                }
                [_] => {
                    let span = (width * 3.).max(60e-12);
                    // Start the last ramp at least one scan step before
                    // the quiet receiver crossing. A later glitch can change
                    // setup timing, so this is an artificial limit. Reject
                    // peaks at the cut-off and excursions beyond the window.
                    let lead = (self.ramp_lead(rise, width) - SCAN_RESOLUTION).max(0.);
                    for &(i, [driver, receiver]) in &transitions {
                        windows.push(Window {
                            rise,
                            width,
                            lo: driver.min(receiver) - span,
                            hi: (driver + span).max(receiver + lead),
                            victim: Some(i),
                            seeds: vec![driver, receiver],
                        });
                    }
                }
                _ => return Err("invalid STA aggressor window".into()),
            }
        }
        Ok(windows)
    }

    fn scan(
        &self,
        window: &Window,
        mut simulate: impl FnMut(f64) -> Result<Trial>,
    ) -> Result<(Trial, f64)> {
        let mut chosen = window.seeds[0];
        let mut best = simulate(chosen)?;
        let mut consider = |offset, chosen: &mut f64| -> Result<()> {
            let trial = simulate(offset)?;
            if self.better(trial.delay(), best.delay()) {
                best = trial;
                *chosen = offset;
            }
            Ok(())
        };
        for &seed in &window.seeds[1..] {
            consider(seed, &mut chosen)?;
        }
        // Refine each window independently. An incumbent from another
        // polarity must not steer the scan away from this window's peak.
        let (mut left, mut right) = (window.lo, window.hi);
        while right > left {
            let step = (right - left) / 16.;
            for k in 0..=16 {
                consider(
                    (left + step * k as f64).clamp(window.lo, window.hi),
                    &mut chosen,
                )?;
            }
            if step <= SCAN_RESOLUTION {
                break;
            }
            left = (chosen - step).max(window.lo);
            right = (chosen + step).min(window.hi);
        }
        Ok((best, chosen))
    }

    fn check_window(
        &self,
        net: &str,
        window: &Window,
        at: Option<f64>,
        trial: &Trial,
    ) -> Result<()> {
        let Some(i) = window.victim else {
            return Ok(());
        };
        let stage = &self.stages[i];
        let point = &self.path.points[stage.driver];
        // A helpful edge naturally does least good at a boundary.
        if window.rise != (point.rise ^ self.design.dump.setup) {
            return Ok(());
        }
        if at.is_some_and(|t| t - window.lo <= SCAN_RESOLUTION || window.hi - t <= SCAN_RESOLUTION)
        {
            return Err(format!(
                "aggressor {net} optimum at unbounded search limit on {}",
                point.net
            )
            .into());
        }
        for j in [stage.driver, stage.end] {
            let crossing = trial.times[j] - trial.times[0];
            if !(window.lo..=window.hi).contains(&crossing) {
                return Err(format!(
                    "{} crossing outside unbounded search window for {net}",
                    self.path.points[j].pin
                )
                .into());
            }
        }
        Ok(())
    }

    pub fn aligned(&self, v: &Vector, quiet: &Trial) -> Result<(Trial, String)> {
        let d = self.design.dump;
        let bench = &self.design.bench;
        let mut nets = self.nets.clone();
        let mut drivers = Vec::new();
        for (net, victims) in &self.neighbours {
            // drive() already clamps the launch pin with a primed waveform.
            // A second source anywhere on that clock net cannot reproduce it.
            if net == &self.path.points[0].net {
                return Err(format!("unsupported launch clock aggressor on {net}").into());
            }
            let mut candidates = d.pins.values().filter(|p| p.driver && &p.net == net);
            let pin = candidates
                .next()
                .ok_or_else(|| format!("no aggressor driver for {net}"))?;
            if candidates.next().is_some() {
                return Err("multiple aggressor drivers".into());
            }
            let node = self.design.rc.terminal(&pin.name, net)?;
            let windows = self.windows(pin, victims, quiet)?;
            nets.insert(net.clone());
            drivers.push(Aggressor {
                net: net.clone(),
                node,
                windows,
            });
        }
        let mut cards = self.drive(&self.stages[0])? + &self.wires(&nets, false)?;
        for s in &self.stages {
            cards += &self.stamp(s, v);
        }
        let simulate = |selected: &[(&Window, f64)]| -> Result<Trial> {
            let mut text = cards.clone();
            for (driver, &(window, offset)) in drivers.iter().zip(selected) {
                text += &self.source(
                    &driver.node,
                    window.rise,
                    window.width,
                    bench.launch + offset,
                    false,
                )?;
            }
            bench.run(&text, &self.probes)
        };
        let mut selected: Vec<_> = drivers
            .iter()
            .map(|d| {
                let window = &d.windows[0];
                (window, window.seeds[0])
            })
            .collect();
        let mut best = simulate(&selected)?;
        for (i, driver) in drivers.iter().enumerate() {
            let mut winner = selected[i];
            for window in &driver.windows {
                let (trial, offset) = self.scan(window, |at| {
                    selected[i] = (window, at);
                    simulate(&selected)
                })?;
                self.check_window(&driver.net, window, Some(offset), &trial)?;
                if self.better(trial.delay(), best.delay()) {
                    best = trial;
                    winner = (window, offset);
                }
            }
            selected[i] = winner;
        }
        // Later selections can move a crossing out of an earlier search,
        // even when the response inside that window was flat.
        for driver in &drivers {
            for window in &driver.windows {
                self.check_window(&driver.net, window, None, &best)?;
            }
        }
        let report = drivers
            .iter()
            .zip(selected)
            .map(|(driver, (window, at))| window.json(&driver.net, at))
            .collect::<Vec<_>>()
            .join(",");
        Ok((best, report))
    }

    pub fn attribution(&self, vector: &Vector, quiet: &Trial, aligned: &Trial) -> Result<String> {
        let mut rows = Vec::new();
        let mut sum = 0.;
        let pts = &self.path.points;
        for s in &self.stages {
            let sta = pts[s.end].arrival - pts[s.start].arrival;
            let base = self.drive(s)? + &self.stamp(s, vector);
            let bench = &self.design.bench;
            let driver = &pts[s.driver];
            // Leave STA interconnect in place until the wire substitution.
            let table = if s.cell.is_some() {
                let mut cards = base.clone();
                if driver.load > 0. {
                    writeln!(
                        cards,
                        "Ctable {} 0 {:e}",
                        self.probes[s.driver].node, driver.load
                    )?;
                }
                bench.run(&cards, &self.probes[s.start..=s.driver])?.delay()
                    + (pts[s.end].arrival - driver.arrival)
            } else {
                sta
            };
            let cards = base + &self.wires(&BTreeSet::from([driver.net.clone()]), true)?;
            let wire = bench.run(&cards, &self.probes[s.start..=s.end])?.delay();
            let slew = quiet.times[s.end] - quiet.times[s.start];
            let coupling = aligned.times[s.end] - aligned.times[s.start];
            let terms = [table - sta, wire - table, slew - wire, coupling - slew];
            sum += terms.iter().sum::<f64>();
            rows.push(format!(
                r#"{{"from":{},"to":{},"sta":{sta:e},"table":{:e},"wire":{:e},"slew":{:e},"coupling":{:e},"gap":{:e}}}"#,
                q(&pts[s.start].pin),q(&pts[s.end].pin),terms[0],terms[1],terms[2],terms[3],coupling-sta));
        }
        let gap = aligned.delay() - (pts.last().unwrap().arrival - pts[0].arrival);
        if (sum - gap).abs() > 1e-15 {
            return Err("attribution residual exceeds 1 fs".into());
        }
        Ok(rows.join(","))
    }
}
