use super::*;
use crate::rc::slice::Extraction;
use clock::Clock;
use input::{Dump, Point, TimingPath};
use measure::{Bench, Probe, Trial};
use power::{Power, Rail};

pub struct Design<'a> {
    pub dump: &'a Dump,
    pub fanin: BTreeMap<&'a str, Vec<&'a str>>,
    pub cell_driven: BTreeSet<&'a str>,
    // None marks a multiply driven net.
    pub drivers: BTreeMap<&'a str, Option<&'a input::Pin>>,
    pub rc: Extraction,
    pub power: Power,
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

pub struct CellLibrary {
    pub ports: BTreeMap<String, Vec<String>>,
    pub normalized: Option<String>,
}

pub fn subckts(text: &str, dir: &Path) -> Result<CellLibrary> {
    use crate::cards;
    let mut result = BTreeMap::new();
    let mut lines = text.split_inclusive('\n').enumerate().peekable();
    let mut physical = cards::PhysicalCards::default();
    let mut staged = String::with_capacity(text.len());
    let mut changed = false;
    while let Some((_, raw)) = lines.next() {
        let line = physical.spice_line(raw, false);
        let (cmd, args) = cards::split(line);
        if cmd.eq_ignore_ascii_case(".subckt") || cmd.eq_ignore_ascii_case(".macro") {
            let mut card = cards::fold_continuations(line, &mut lines, &mut physical).into_owned();
            cards::normalize_spice_header(&mut card);
            let (_, args) = cards::split(&card);
            let (name, ports, _) = crate::front::subckt_header(args)?;
            if result.insert(name.to_ascii_lowercase(), ports).is_some() {
                return Err(format!("duplicate subckt {name}").into());
            }
            // ngspice 47 silently treats adjacent comma-separated formals
            // as a single name. Preserve defaults and the original directive
            // so that .macro still pairs with .eom in the staged library.
            let tail = &args[name.len()..];
            let (pins, defaults) = tail.split_at(tail.find('=').unwrap_or(tail.len()));
            changed |= pins.contains(',') || pins.starts_with('(');
            writeln!(
                staged,
                "{cmd} {name} {}{defaults}",
                pins.replace(',', " ").trim_start()
            )?;
        } else if cards::is_include(cmd) || cards::is_bare_include(cmd, args) {
            // Moving the library to scratch must preserve relative includes.
            let card = cards::fold_continuations(line, &mut lines, &mut physical);
            let (_, args) = cards::split(&card);
            let lib = cmd.eq_ignore_ascii_case(".lib");
            let (file, rest) = cards::include_file(args, lib)?;
            if lib && rest.is_empty() {
                writeln!(staged, "{card}")?;
            } else {
                writeln!(
                    staged,
                    "{cmd} \"{}\" {rest}",
                    cards::deck_path(dir, file).display()
                )?;
            }
        } else {
            staged.push_str(raw);
        }
    }
    Ok(CellLibrary {
        ports: result,
        normalized: changed.then_some(staged),
    })
}

#[test]
fn sta_paths_reads_logical_spice_cell_headers() -> Result<()> {
    for header in [
        ".subckt BUF Y VDD A\n+VSS",
        ".subckt BUF Y VDD A\n* supply\n+ VSS",
        ".subckt BUF Y,VDD,A,VSS",
        ".macro BUF Y VDD A VSS",
        ".SUBCKT BUF (Y VDD A VSS) // buffer",
        ".subckt BUF(Y,VDD,A,VSS) params:drive=1",
    ] {
        let cells = subckts(header, Path::new("."))?;
        assert_eq!(cells.ports["buf"], ["y", "vdd", "a", "vss"], "{header}");
    }
    let src = ".subckt BUF Y,VDD,A,VSS params: gain={max(1,2)}\nR1 Y A 1k\n.ends\n";
    let cells = subckts(src, Path::new("."))?;
    assert_eq!(
        cells.normalized.unwrap(),
        src.replace("Y,VDD,A,VSS", "Y VDD A VSS")
    );
    let mac = ".macro BUF Y,VDD,A,VSS\n.eom\n";
    assert_eq!(
        subckts(mac, Path::new("."))?.normalized.unwrap(),
        ".macro BUF Y VDD A VSS\n.eom\n"
    );
    assert!(subckts(".subckt BUF A Y\n.ends\n.macro buf Y A", Path::new(".")).is_err());
    Ok(())
}

type Vector = BTreeMap<String, bool>;
enum Port {
    Input,
    Output,
    Node(String),
    Side(String, String),
}
struct Cell {
    name: String,
    ports: Vec<Port>,
    input: Rail,
    output: Rail,
    sides: Vec<String>,
    other_outputs: Vec<String>,
    data: Option<Rail>,
    index: usize,
}
impl Cell {
    fn stamp(&self, input: &str, output: &str, vector: &Vector) -> String {
        let nodes = self
            .ports
            .iter()
            .map(|port| match port {
                Port::Input => input,
                Port::Output => output,
                Port::Node(node) => node,
                Port::Side(net, high) if vector[net] => high,
                Port::Side(..) => "0",
            })
            .collect::<Vec<_>>()
            .join(" ");
        format!("X{} {nodes} {}\n", self.index, self.name)
    }
}

struct Aggressor<'a> {
    pin: &'a input::Pin,
    victims: &'a BTreeSet<String>,
    node: String,
    swing: f64,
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
    clock: Option<Clock>,
}
impl Window {
    fn json(&self, net: &str, offset: f64) -> String {
        let edge = if self.rise { "rise" } else { "fall" };
        let period = self.clock.as_ref().map_or_else(String::new, |c| {
            format!(
                r#","clock_period":{:e},"estimated":{}"#,
                c.period, c.estimated
            )
        });
        format!(
            r#"{{"net":{},"edge":"{edge}","window":"{}","min":{:e},"max":{:e},"offset":{offset:e}{period}}}"#,
            q(net),
            if self.clock.is_some() {
                "periodic"
            } else if self.victim.is_some() {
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
    launch_swing: f64,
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

    fn aggressor_swing(&self, pin: &input::Pin) -> Result<f64> {
        let nominal = self.dump.vdd();
        let unresolved = || format!("unresolved aggressor supply for {}", pin.name);
        let Some(formals) = self.ports.get(&pin.cell.to_ascii_lowercase()) else {
            return if self.power.multi_rail(nominal) {
                Err(unresolved().into())
            } else {
                Ok(nominal)
            };
        };
        let (_, output) = pin.name.rsplit_once('/').ok_or_else(unresolved)?;
        let supplies = self.power.bind(&pin.cell, formals, &[output], nominal)?;
        Ok(supplies.signal(&pin.cell, output, true)?.volts)
    }

    // OpenSTA marks an inout pad as a potential driver in both directions.
    // Keep a launching pad active. At the endpoint or on a cell-driven
    // neighbour it contributes its external load like an output port.
    fn drives(&self, pin: &input::Pin, path: &TimingPath) -> bool {
        pin.driver
            && !(pin.cell.is_empty()
                && pin.name != path.points[0].pin
                && (pin.name == path.endpoint || self.cell_driven.contains(pin.net.as_str()))
                && self.rc.inout_port(&pin.name))
    }

    fn another_driver(&self, driver: &input::Pin, path: &TimingPath) -> bool {
        matches!(self.drivers.get(driver.net.as_str()), Some(None))
            && self.dump.pins.values().any(|pin| {
                pin.net == driver.net && pin.name != driver.name && self.drives(pin, path)
            })
    }

    fn open_output(&self, pin: &input::Pin) -> bool {
        // Empty names are independent opens. A named stub can still carry
        // extracted wire load, and a missing SPEF pin on a real net is an error.
        pin.net.is_empty()
            || (!self.rc.has_net(&pin.net)
                && !self
                    .dump
                    .pins
                    .values()
                    .any(|p| p.net == pin.net && p.name != pin.name))
    }

    fn side_constant(&self, net: &str) -> Result<Option<bool>> {
        match self.drivers.get(net) {
            Some(Some(pin)) => self.constant(pin),
            Some(None) | None => Ok(None),
        }
    }

    fn constant(&self, pin: &input::Pin) -> Result<Option<bool>> {
        if pin.constant.is_some()
            || pin.cell.is_empty()
            || pin.windows.iter().any(|w| w.as_slice() != [0.])
        {
            return Ok(pin.constant);
        }
        // A frozen observation may omit logic values. Missing arrival alone
        // is not evidence of a tie. Require a single output and only rails
        // on the other formals, then solve the actual driver at this corner.
        let Some(formals) = self.ports.get(&pin.cell.to_ascii_lowercase()) else {
            return Ok(None);
        };
        let Some((_, output)) = pin.name.rsplit_once('/') else {
            return Ok(None);
        };
        if !formals.iter().any(|name| name.eq_ignore_ascii_case(output)) {
            return Ok(None);
        }
        let supplies = self
            .power
            .bind(&pin.cell, formals, &[output], self.dump.vdd())?;
        let mut nodes = Vec::new();
        for formal in formals {
            if formal.eq_ignore_ascii_case(output) {
                nodes.push("out");
            } else if let Some(node) = supplies.nodes.get(&formal.to_ascii_lowercase()) {
                nodes.push(node.as_str());
            } else {
                return Ok(None);
            }
        }
        let swing = supplies.signal(&pin.cell, output, true)?.volts;
        let y = self
            .bench
            .op(&format!("Xtie {} {}\n", nodes.join(" "), pin.cell))?
            / swing;
        if y <= self.dump.threshold("slew_lower", false) {
            Ok(Some(false))
        } else if y >= self.dump.threshold("slew_upper", true) {
            Ok(Some(true))
        } else {
            Err(format!("indeterminate tie output {}", pin.name).into())
        }
    }

    fn cell(&self, i: usize, a: &Point, b: &Point, path: &TimingPath) -> Result<Cell> {
        let (inst, input, output) = a.cell_arc(b)?;
        let formals = self
            .ports
            .get(&a.cell.to_ascii_lowercase())
            .ok_or_else(|| format!("no SPICE subckt for {}", a.cell))?;
        let data = self.dump.launch_data.get(&a.cell);
        if input.eq_ignore_ascii_case(output)
            || data.is_some_and(|pin| {
                pin.eq_ignore_ascii_case(input) || pin.eq_ignore_ascii_case(output)
            })
        {
            return Err("overlapping cell pin roles".into());
        }
        let mut signals = vec![input, output];
        signals.extend(data.map(String::as_str));
        let supplies = self
            .power
            .bind(&a.cell, formals, &signals, self.dump.vdd())?;
        let signal = |pin, output| supplies.signal(&a.cell, pin, output);
        let mut sides = Vec::new();
        let mut other_outputs = Vec::new();
        let mut ports = Vec::new();
        for formal in formals {
            let lower = formal.to_ascii_lowercase();
            let role = if formal.eq_ignore_ascii_case(input) {
                Port::Input
            } else if formal.eq_ignore_ascii_case(output) {
                Port::Output
            } else if data.is_some_and(|d| d.eq_ignore_ascii_case(formal)) {
                // D is sampled before launch, even when its cone feeds back from Q.
                Port::Node("data".into())
            } else if let Some(node) = supplies.nodes.get(&lower) {
                Port::Node(node.clone())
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
                if pin.driver && self.open_output(pin) {
                    Port::Node(format!("@unused{i}_{}", ports.len()))
                } else if pin.driver {
                    if self.another_driver(pin, path) {
                        return Err(
                            format!("multiple drivers on sibling output {}", pin.net).into()
                        );
                    }
                    other_outputs.push(pin.net.clone());
                    Port::Node(self.rc.terminal(&pin.name, &pin.net)?)
                } else {
                    if !sides.contains(&pin.net) {
                        sides.push(pin.net.clone());
                    }
                    Port::Side(pin.net.clone(), signal(formal, false)?.node)
                }
            };
            ports.push(role);
        }
        if data.is_some() && i != 0 {
            return Err("sequential cell inside data path".into());
        }
        Ok(Cell {
            name: a.cell.clone(),
            input: signal(input, false)?,
            output: signal(output, true)?,
            ports,
            sides,
            other_outputs,
            data: data.map(|pin| signal(pin, false)).transpose()?,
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
                level: d.threshold(kind, p.rise),
            });
        }
        let mut stages = Vec::new();
        let mut nets = BTreeSet::new();
        let mut start = 0;
        while start + 1 < pts.len() {
            let driver = start + usize::from(!design.drives(&d.pins[&pts[start].pin], path));
            let end = driver + 1;
            if end >= pts.len()
                || !design.drives(&d.pins[&pts[driver].pin], path)
                || design.drives(&d.pins[&pts[end].pin], path)
                || pts[driver].net != pts[end].net
                || pts[driver].rise != pts[end].rise
                || !nets.insert(pts[driver].net.clone())
            {
                return Err("invalid driver/receiver sequence".into());
            }
            // The dump gives no enable state or off-state model for a
            // second driver. Neither an open pin nor a fixed capacitance
            // establishes its load. Keep inout receivers as ordinary loads.
            let net = &pts[driver].net;
            if design.another_driver(&d.pins[&pts[driver].pin], path) {
                return Err(format!("multiple drivers on path net {net}").into());
            }
            design.rc.connected(&pts[driver].pin, &pts[end].pin)?;
            let cell = if start == driver {
                None
            } else {
                Some(design.cell(start, &pts[start], &pts[driver], path)?)
            };
            stages.push(Stage {
                start,
                driver,
                end,
                cell,
            });
            start = end;
        }
        if !pts[0].cell.is_empty() && !stages[0].cell.as_ref().is_some_and(|c| c.data.is_some()) {
            return Err("launch flop needs launch_data mapping".into());
        }
        // Each interconnect carries its driver's swing to both probes,
        // including a primary output with no cell of its own.
        let launch_swing = stages
            .iter()
            .find_map(|s| s.cell.as_ref())
            .map_or(d.vdd(), |c| c.input.volts);
        let mut swing = launch_swing;
        if stages[0].cell.is_some() {
            probes[0].level *= swing;
        }
        for stage in &stages {
            if let Some(cell) = &stage.cell {
                if cell.input.volts != swing {
                    return Err(
                        format!("inconsistent supply domain at {}", pts[stage.start].pin).into(),
                    );
                }
                swing = cell.output.volts;
            }
            probes[stage.driver].level *= swing;
            probes[stage.end].level *= swing;
        }
        // The subcircuit drives every output, including pins outside the
        // selected arc. Keep their distributed loads in both transients.
        let path_nets = nets.clone();
        for cell in stages.iter().filter_map(|s| s.cell.as_ref()) {
            nets.extend(cell.other_outputs.iter().cloned());
        }
        let neighbours = design.rc.neighbours(&nets);
        // Off-path outputs have no STA points for aggressor alignment.
        if neighbours
            .values()
            .any(|victims| !victims.is_subset(&path_nets))
        {
            return Err("unsupported aggressor on a sibling output".into());
        }
        Ok(Self {
            design,
            path,
            launch_swing,
            stages,
            neighbours,
            nets,
            probes,
        })
    }

    fn check_sides(&self) -> Result<()> {
        let mut pending = Vec::new();
        for cell in self.stages.iter().filter_map(|s| s.cell.as_ref()) {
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
            if self.neighbours.contains_key(net) && self.design.side_constant(net)?.is_none() {
                return Err(format!("unsupported side-input aggressor on {net}").into());
            }
        }
        Ok(())
    }

    fn vectors(&self) -> Result<Vec<Vector>> {
        self.check_sides()?;
        let mut vectors = vec![Vector::new()];
        for stage in &self.stages {
            let Some(cell) = &stage.cell else { continue };
            let a = &self.path.points[stage.start];
            let b = &self.path.points[stage.driver];
            let mut fixed = Vector::new();
            let mut free = Vec::new();
            for net in &cell.sides {
                if let Some(value) = self.design.side_constant(net)? {
                    fixed.insert(net.clone(), value);
                } else {
                    free.push(net);
                }
            }
            if free.len() > 12 {
                return Err("unsupported side-input fanin or reconvergence".into());
            }
            let mut valid = Vec::new();
            for mask in 0..1usize << free.len() {
                let mut local = fixed.clone();
                for (i, &net) in free.iter().enumerate() {
                    local.insert(net.clone(), mask & (1 << i) != 0);
                }
                // A flop needs sequential stimulus. Its Q transition is
                // checked after the priming cycle in the full transient.
                let mut ok = true;
                if cell.data.is_none() {
                    for after in [false, true] {
                        let input = if a.rise == after {
                            &cell.input.node
                        } else {
                            "0"
                        };
                        let y = self.design.bench.op(&cell.stamp(input, "out", &local))?;
                        let high = y > self.probes[stage.driver].level;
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

    fn source(
        &self,
        node: &str,
        rise: bool,
        width: f64,
        at: f64,
        prime: bool,
        swing: f64,
    ) -> Result<String> {
        let d = self.design.dump;
        if width <= 0. || !width.is_finite() {
            return Err("missing STA slew".into());
        }
        let t = at - clock::lead(d, rise, width);
        if t <= 0. || t + width >= self.design.bench.stop {
            return Err("transition outside transient".into());
        }
        let (a, b) = if rise { (0., swing) } else { (swing, 0.) };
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
        let data = stage.cell.as_ref().and_then(|c| c.data.as_ref());
        let width = self.design.dump.ramp(p.slew, p.rise);
        let swing = stage
            .cell
            .as_ref()
            .map_or(self.launch_swing, |cell| cell.input.volts);
        let mut cards = self.source(
            &self.probes[stage.start].node,
            p.rise,
            width,
            launch,
            data.is_some(),
            swing,
        )?;
        if let Some(data) = data {
            cards += &self.source(
                "data",
                self.path.points[stage.driver].rise,
                width,
                launch * 0.66,
                false,
                data.volts,
            )?;
        }
        Ok(cards)
    }
    fn wires(&self, nets: &BTreeSet<String>, isolated: bool) -> Result<String> {
        let mut cards = self.design.rc.spice(nets)?;
        for (i, pin) in self.design.dump.pins.values().enumerate() {
            if !nets.contains(&pin.net) || pin.cap == 0. || self.design.drives(pin, self.path) {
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
        let launch = &self.stages[0];
        let gated = launch
            .cell
            .as_ref()
            .is_some_and(|c| c.data.is_some() && !c.sides.is_empty());
        let mut best: Option<(Vector, Trial)> = None;
        for v in self.vectors()? {
            let mut cards = base.clone();
            for s in &self.stages {
                cards += &self.stamp(s, &v);
            }
            // Static controls can hold Q at either rail through both cycles.
            // Only a missing Q edge rejects a vector. Keep ambiguous edges,
            // downstream failures and incomplete simulations inconclusive.
            let trial = match self.design.bench.run(&cards, &self.probes) {
                Err(e)
                    if gated
                        && e.downcast_ref::<measure::NoCrossing>()
                            .is_some_and(|missing| missing.probe == launch.driver) =>
                {
                    continue
                }
                result => result?,
            };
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
        elapsed: f64,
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
            let window = pin.windows[usize::from(rise)].as_slice();
            let width = d.ramp(*window.first().ok_or("missing aggressor slew")?, rise);
            let clock = Clock::from_pin(d, pin, rise)?;
            // A dump can contain paths launched by different clocks. Keep
            // the slew but discard bounds belonging to another launch.
            let window = if matches!(pin.activity, input::Activity::Data)
                && !pin.related_launch_clocks.contains(&self.path.launch_clock)
            {
                &window[..1]
            } else {
                window
            };
            match window {
                [_, a, b] if a <= b => {
                    let mut lo = *a - self.path.window_origin;
                    let mut hi = *b - self.path.window_origin;
                    let mut seeds: Vec<_> =
                        transitions.iter().flat_map(|&(_, times)| times).collect();
                    if let Some(c) = &clock {
                        // Choose one repetition for reporting, then fold each
                        // victim into that repetition before clamping its seed.
                        let mid = lo.midpoint(hi) - elapsed;
                        let shift = ((seeds[0] - mid) / c.period).round() * c.period - elapsed;
                        lo += shift;
                        hi += shift;
                        if !(lo.is_finite() && hi.is_finite()) {
                            return Err("invalid clock phase".into());
                        }
                        for t in &mut seeds {
                            *t -= ((*t - lo.midpoint(hi)) / c.period).round() * c.period;
                        }
                    }
                    for t in &mut seeds {
                        *t = t.clamp(lo, hi);
                    }
                    windows.push(Window {
                        rise,
                        width,
                        lo,
                        hi,
                        victim: None,
                        clock,
                        seeds,
                    });
                }
                [_] => {
                    let span = (width * 3.).max(60e-12);
                    // Start the last ramp at least one scan step before
                    // the quiet receiver crossing. A later glitch can change
                    // setup timing, so this is an artificial limit. Reject
                    // peaks at the cut-off and excursions beyond the window.
                    let lead = (clock::lead(d, rise, width) - SCAN_RESOLUTION).max(0.);
                    for &(i, [driver, receiver]) in &transitions {
                        windows.push(Window {
                            rise,
                            width,
                            lo: driver.min(receiver) - span,
                            hi: (driver + span).max(receiver + lead),
                            victim: Some(i),
                            seeds: vec![driver, receiver],
                            clock: None,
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

    pub fn aligned(&self, v: &Vector, quiet: &Trial) -> Result<(Trial, String, bool)> {
        let d = self.design.dump;
        let mut nets = self.nets.clone();
        let mut drivers = Vec::new();
        for (net, victims) in &self.neighbours {
            // drive() already clamps the launch pin with a primed waveform.
            // A second source anywhere on that clock net cannot reproduce it.
            if net == &self.path.points[0].net {
                return Err(format!("unsupported launch clock aggressor on {net}").into());
            }
            let mut candidates = d
                .pins
                .values()
                .filter(|p| &p.net == net && self.design.drives(p, self.path));
            let pin = candidates
                .next()
                .ok_or_else(|| format!("no aggressor driver for {net}"))?;
            if candidates.next().is_some() {
                return Err("multiple aggressor drivers".into());
            }
            // A static rail supplies no switching edge. Keep its coupling
            // capacitance grounded, just as in the quiet deck.
            if self.design.constant(pin)?.is_some() {
                continue;
            }
            let node = self.design.rc.terminal(&pin.name, net)?;
            nets.insert(net.clone());
            let swing = self.design.aggressor_swing(pin)?;
            drivers.push(Aggressor {
                pin,
                node,
                swing,
                victims,
            });
        }
        let mut cards = self.drive(&self.stages[0])? + &self.wires(&nets, false)?;
        for s in &self.stages {
            cards += &self.stamp(s, v);
        }
        let count = clock::phase_count(self.path, drivers.iter().map(|d| d.pin))?;
        let mut best = self.align_phase(&drivers, &cards, quiet, 0.)?;
        for i in 1..count {
            let elapsed = f64::from(i) * self.path.launch_period;
            let trial = self.align_phase(&drivers, &cards, quiet, elapsed)?;
            if self.better(trial.0.delay(), best.0.delay()) {
                best = trial;
            }
        }
        Ok(best)
    }

    fn align_phase(
        &self,
        drivers: &[Aggressor<'_>],
        cards: &str,
        quiet: &Trial,
        elapsed: f64,
    ) -> Result<(Trial, String, bool)> {
        let d = self.design.dump;
        let bench = &self.design.bench;
        let windows = drivers
            .iter()
            .map(|driver| self.windows(driver.pin, driver.victims, quiet, elapsed))
            .collect::<Result<Vec<_>>>()?;
        let launch = &self.path.points[0];
        let deadline = bench.launch + (self.path.required - launch.arrival);
        // Even a ramp already in the deck can cause a later re-crossing.
        if d.setup && bench.stop < deadline && windows.iter().flatten().any(|w| w.clock.is_some()) {
            return Err(
                "setup with a periodic aggressor requires --stop to cover the required time".into(),
            );
        }
        let simulate = |selected: &[(&Window, f64)]| -> Result<Trial> {
            let mut until = if d.setup {
                bench.stop
            } else {
                *quiet.times.last().unwrap()
            };
            loop {
                let mut text = cards.to_owned();
                let mut next = f64::INFINITY;
                for (driver, &(w, offset)) in drivers.iter().zip(selected) {
                    let at = bench.launch + offset;
                    if let Some(clock) = &w.clock {
                        let fraction = if w.hi > w.lo {
                            (offset - w.lo) / (w.hi - w.lo)
                        } else {
                            0.
                        };
                        next = next.min(clock.stamp(
                            &mut text,
                            &driver.node,
                            d,
                            (w.rise, at, w.width, driver.swing),
                            fraction,
                            until,
                        )?);
                    } else {
                        text +=
                            &self.source(&driver.node, w.rise, w.width, at, false, driver.swing)?;
                    }
                }
                if next == f64::INFINITY {
                    return bench.run(&text, &self.probes);
                }
                // Clock feedthrough before the launch ramp is not a data
                // crossing. Use the same lower bound in both simulators.
                let after =
                    bench.launch - clock::lead(d, launch.rise, d.ramp(launch.slew, launch.rise));
                let trial = bench.run_after(&text, &self.probes, after)?;
                until = *trial.times.last().unwrap();
                if next > until {
                    return Ok(trial);
                }
            }
        };
        let mut selected: Vec<_> = windows
            .iter()
            .map(|choices| {
                let window = &choices[0];
                (window, window.seeds[0])
            })
            .collect();
        let mut best = simulate(&selected)?;
        for (i, choices) in windows.iter().enumerate() {
            let mut winner = selected[i];
            for window in choices {
                let (trial, offset) = self.scan(window, |at| {
                    selected[i] = (window, at);
                    simulate(&selected)
                })?;
                self.check_window(&drivers[i].pin.net, window, Some(offset), &trial)?;
                if self.better(trial.delay(), best.delay()) {
                    best = trial;
                    winner = (window, offset);
                }
            }
            selected[i] = winner;
        }
        // Later selections can move a crossing out of an earlier search,
        // even when the response inside that window was flat.
        for (driver, choices) in drivers.iter().zip(&windows) {
            for window in choices {
                self.check_window(&driver.pin.net, window, None, &best)?;
            }
        }
        let estimated = selected
            .iter()
            .any(|(w, _)| w.clock.as_ref().is_some_and(|c| c.estimated));
        let report = drivers
            .iter()
            .zip(selected)
            .map(|(driver, (window, at))| window.json(&driver.pin.net, at))
            .collect::<Vec<_>>()
            .join(",");
        Ok((best, report, estimated))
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
            let mut nets = BTreeSet::from([driver.net.clone()]);
            if let Some(cell) = &s.cell {
                nets.extend(cell.other_outputs.iter().cloned());
            }
            let cards = base + &self.wires(&nets, true)?;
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
