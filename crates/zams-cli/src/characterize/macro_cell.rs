//! Flat macro terminals and explicitly sensitized, single-input transitions.
use super::{
    engine, liberty,
    oracle::crossing,
    spec::{list, number, string},
    Report, Result, Spec,
};
use crate::{deck::LoadedDeck, Exit};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};
use zams_solve::{linear::Backend, voltage, Circuit, Config, Simulator, Source, GROUND};

#[derive(Clone)]
pub(super) struct Pin {
    pub name: String,
    pub output: bool,
    rail: usize,
}
#[derive(Clone, Copy)]
pub(super) struct Arc {
    pub input: usize,
    pub output: usize,
    pub before: usize,
    pub after: usize,
}
#[derive(Clone)]
pub(super) struct MacroSpec {
    pub name: String,
    supplies: Vec<(String, f64)>,
    pub pins: Vec<Pin>,
    pub states: Vec<String>,
    pub arcs: Vec<Arc>,
    gmin: f64,
    temp: Option<f64>,
}

fn ident(s: &str) -> Result<String> {
    zams_cli::cosim_config::reader::identifier(s)?;
    if s.contains('$') {
        return Err("invalid macro identifier".into());
    }
    Ok(s.to_owned())
}
fn strings(s: &str) -> Result<Vec<&str>> {
    if s.trim() == "[]" {
        return Ok(vec![]);
    }
    list(s)?.into_iter().map(string).collect()
}

impl MacroSpec {
    pub fn parse(mut fields: BTreeMap<&str, &str>) -> Result<Self> {
        let name = ident(string(fields.remove("name").ok_or("missing macro name")?)?)?;
        let mut supplies = vec![];
        let mut names = BTreeSet::new();
        for entry in strings(fields.remove("supplies").ok_or("missing supplies")?)? {
            let (n, value) = entry.split_once(':').ok_or("expected supply:volts")?;
            let v = number(value)?;
            if !names.insert(n.to_ascii_lowercase())
                || !(0.1..=10.).contains(&v)
                || n.eq_ignore_ascii_case("vss")
            {
                return Err("invalid or duplicate supply (vss is ground)".into());
            }
            supplies.push((ident(n)?, v));
        }
        if supplies.is_empty() {
            return Err("empty supplies".into());
        }
        let mut pins = vec![];
        for entry in strings(fields.remove("pins").unwrap_or("[]"))? {
            let parts = entry.split(':').collect::<Vec<_>>();
            let [n, dir, supply] = parts[..] else {
                return Err("expected pin:input|output:supply".into());
            };
            if !names.insert(n.to_ascii_lowercase()) || n.eq_ignore_ascii_case("vss") {
                return Err("duplicate terminal".into());
            }
            let output = match dir {
                "input" => false,
                "output" => true,
                _ => return Err("invalid direction".into()),
            };
            let rail = supplies
                .iter()
                .position(|p| p.0 == supply)
                .ok_or("undeclared supply")?;
            pins.push(Pin {
                name: ident(n)?,
                output,
                rail,
            });
        }
        pins.sort_by_key(|p| p.output);
        let width = pins.iter().filter(|p| !p.output).count();
        let mut states = Vec::new();
        for state in strings(fields.remove("states").unwrap_or("[\"-\"]"))? {
            let state = if state == "-" { "" } else { state };
            if state.len() != width
                || !state.bytes().all(|b| matches!(b, b'0' | b'1'))
                || states.iter().any(|x| x == state)
            {
                return Err("invalid or duplicate macro state".into());
            }
            states.push(state.to_owned());
        }
        if states.is_empty() {
            return Err("empty macro states".into());
        }
        let mut arcs = vec![];
        let mut seen = BTreeSet::new();
        for entry in strings(fields.remove("arcs").unwrap_or("[]"))? {
            let parts = entry.split(':').collect::<Vec<_>>();
            let [a, y, bits] = parts[..] else {
                return Err("expected input:output:initial_bits".into());
            };
            let pin = |n: &str, output| {
                pins.iter()
                    .position(|p| p.name == n && p.output == output)
                    .ok_or("undeclared arc pin")
            };
            let input = pin(a, false)?;
            let output = pin(y, true)?;
            let before = states
                .iter()
                .position(|s| s == bits)
                .ok_or("undeclared starting state")?;
            if bits.as_bytes()[input] != b'0' || !seen.insert((input, before)) {
                return Err("expected unique low-to-high arc pair".into());
            }
            let mut end = bits.to_string();
            end.replace_range(input..input + 1, "1");
            let after = states
                .iter()
                .position(|s| s == &end)
                .ok_or("undeclared ending state")?;
            arcs.push(Arc {
                input,
                output,
                before,
                after,
            });
        }
        // Timing functions are the sum of all high minterms. Omitting
        // any input vector would silently assign it a low output.
        if !arcs.is_empty() && (width >= usize::BITS as usize || states.len() != 1 << width) {
            return Err("macro timing requires a complete truth table".into());
        }
        let temp = fields.remove("nom_temperature").map(number).transpose()?;
        let gmin = number(fields.remove("gmin").unwrap_or("1e-12"))?;
        if gmin <= 0. || gmin / 10. == 0. || temp.is_some_and(|t| t <= -273.15) {
            return Err("invalid macro corner".into());
        }
        if let Some(key) = fields.keys().next() {
            return Err(format!("unsupported macro field {key}").into());
        }
        Ok(Self {
            name,
            supplies,
            pins,
            states,
            arcs,
            gmin,
            temp,
        })
    }
    pub fn nominal(&self) -> f64 {
        self.supplies[0].1
    }
    pub fn condition(&self, state: usize, skip: Option<usize>) -> String {
        self.states[state]
            .bytes()
            .enumerate()
            .filter(|(i, _)| Some(*i) != skip)
            .map(|(i, b)| format!("{}{}", if b == b'1' { "" } else { "!" }, self.pins[i].name))
            .collect::<Vec<_>>()
            .join(" & ")
    }
    fn builder(
        &self,
        deck: &LoadedDeck,
        state: usize,
        scale: f64,
        drive: Option<(usize, Source)>,
        load: Option<(usize, f64)>,
    ) -> Result<zams_solve::CircuitBuilder> {
        let mut base = deck.base.clone();
        base.options
            .insert("gmin".into(), (self.gmin * scale).to_string());
        let mut b = deck.builder_from(&base)?;
        for (i, (name, v)) in self.supplies.iter().enumerate() {
            let node = b
                .existing_node(&name.to_ascii_lowercase())
                .ok_or_else(|| Exit::Input.error(format!("missing supply {name}")))?;
            b.named_voltage(
                &format!("vpg{i}"),
                node,
                GROUND,
                Source::Dc(*v),
                Default::default(),
            )?;
        }
        for (i, p) in self.pins.iter().enumerate() {
            let n = b
                .existing_node(&p.name.to_ascii_lowercase())
                .ok_or_else(|| Exit::Input.error(format!("missing pin {}", p.name)))?;
            if p.output {
                if let Some((_, value)) = load.filter(|&(output, _)| output == i) {
                    b.capacitor(n, GROUND, value);
                }
                continue;
            }
            let source = match &drive {
                Some((input, source)) if *input == i => source.clone(),
                _ => Source::Dc(if self.states[state].as_bytes()[i] == b'1' {
                    self.supplies[p.rail].1
                } else {
                    0.
                }),
            };
            b.named_voltage(&format!("vin{i}"), n, GROUND, source, Default::default())?;
        }
        Ok(b)
    }
    fn dc(&self, deck: &LoadedDeck, state: usize, scale: f64) -> Result<Dc> {
        let mut c = self.builder(deck, state, scale, None, None)?.build()?;
        let x = c.operating_point(None, None, &Backend::Sparse)?;
        let rails = self
            .supplies
            .iter()
            .enumerate()
            .map(|(i, (_, v))| -v * voltage(&x, c.branch(&format!("vpg{i}")).unwrap()))
            .collect::<Vec<_>>();
        let currents: Vec<_> = (0..self.states[state].len())
            .map(|i| -voltage(&x, c.branch(&format!("vin{i}")).unwrap()))
            .collect();
        let inputs = self.states[state]
            .bytes()
            .enumerate()
            .filter(|(_, b)| *b == b'1')
            .map(|(i, _)| self.supplies[self.pins[i].rail].1 * currents[i])
            .sum();
        let levels = self
            .pins
            .iter()
            .map(|p| {
                voltage(&x, c.node(&p.name.to_ascii_lowercase()).unwrap()) / self.supplies[p.rail].1
            })
            .collect();
        Ok(Dc {
            total: rails.iter().sum(),
            rails,
            inputs,
            currents,
            levels,
        })
    }
}
struct Dc {
    total: f64,
    rails: Vec<f64>,
    inputs: f64,
    currents: Vec<f64>,
    levels: Vec<f64>,
}

#[derive(Clone, Copy, Default)]
pub(super) struct Sample {
    pub delay: f64,
    pub slew: f64,
    pub energy: f64,
    cap: f64,
    radius: f64,
}
pub(super) struct Model {
    pub arc: Arc,
    pub hidden: bool,
    pub leakage: f64,
    pub samples: [Vec<Sample>; 2],
}
struct Bench<'a> {
    s: &'a Spec,
    m: &'a MacroSpec,
    deck: &'a LoadedDeck,
    pristine: Option<Circuit>,
    fallbacks: usize,
    dc: &'a [Dc],
}
impl Bench<'_> {
    // Measure both edges of each declared single-input transition. Without
    // an arc there is no designated output to load or characterize.
    fn input_capacitance(
        &mut self,
        pin: usize,
        states: &BTreeMap<&str, usize>,
    ) -> Result<Option<f64>> {
        let mut cap = None;
        for (&bits, &low) in states {
            if bits.as_bytes()[pin] != b'0' {
                continue;
            }
            let mut end = bits.to_owned();
            end.replace_range(pin..pin + 1, "1");
            let Some(&high) = states.get(end.as_str()) else {
                continue;
            };
            for pair in [(low, high), (high, low)] {
                for &slew in &self.s.slews {
                    let value = self.sample(pin, pair, slew, None, 1., 1.)?.cap;
                    cap = Some(cap.map_or(value, |old| f64::max(old, value)));
                }
            }
        }
        Ok(cap)
    }

    fn sample(
        &mut self,
        pin: usize,
        (i, j): (usize, usize),
        slew: f64,
        load: Option<(usize, f64)>,
        window: f64,
        refine: f64,
    ) -> Result<Sample> {
        let (s, m, deck, dc) = (self.s, self.m, self.deck, self.dc);
        let up = m.states[i].as_bytes()[pin] == b'0';
        let vin = m.supplies[m.pins[pin].rail].1;
        let mid = s.ramp(slew);
        let end = mid * 1.5 + s.settle * window;
        let step = s.step.min(mid / 40.) / refine;
        let source = Source::Pwl(engine::edge(s, mid, mid, vin, up));
        let build = || m.builder(deck, i, 1., Some((pin, source.clone())), load);
        let c = if s.cold || load.is_none() {
            build()?.build()?
        } else if load.is_some_and(|(_, value)| value == 0.) {
            // A missing load capacitor must never seed the worker's layout.
            self.fallbacks += 1;
            build()?.build()?
        } else {
            // Check restamp eligibility on the first job too, as in Bench::circuit.
            if self.pristine.is_none() {
                self.pristine = Some(build()?.build()?);
            }
            let cache = self.pristine.as_ref().unwrap();
            match build()?.restamp(cache.clone()) {
                Ok(c) => c,
                Err(_) => {
                    self.fallbacks += 1;
                    build()?.build()?
                }
            }
        };
        let y = load.map(|(output, _)| c.node(&m.pins[output].name.to_ascii_lowercase()).unwrap());
        let rails = m
            .supplies
            .iter()
            .enumerate()
            .map(|(i, (_, v))| (c.branch(&format!("vpg{i}")).unwrap(), *v))
            .collect::<Vec<_>>();
        let input = c.branch(&format!("vin{pin}")).unwrap();
        let mut sim = Simulator::new(
            c,
            Config {
                max_step: step,
                initial_step: step / 8.,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let mut energy = 0.;
        let mut charge = 0.;
        let mut wave = Vec::new();
        let mut steps = 0;
        if let Some(y) = y {
            wave.push((0., sim.voltage(y)));
        }
        while sim.time < end {
            if steps >= 2_000_000 {
                return Err("macro step budget exceeded".into());
            }
            steps += 1;
            let (step, _) = sim.step(end)?;
            // At a ramp corner the outgoing displacement current can jump.
            // Integrate each accepted quadratic with its own one-sided limits.
            let integral = |n| {
                let i = |u| step.node_at(n, u);
                (step.end - step.start) * (i(0.) + 4. * i(0.5) + i(1.)) / 6.
            };
            charge -= integral(input);
            if let Some(y) = y {
                energy -= rails.iter().map(|&(n, v)| v * integral(n)).sum::<f64>();
                wave.push((sim.time, sim.voltage(y)));
            }
        }
        sim.finish_transient()?;
        charge -= dc[i].currents[pin] * mid + dc[j].currents[pin] * (end - mid);
        let mut point = Sample {
            cap: (charge / vin).abs(),
            ..Default::default()
        };
        if !point.cap.is_finite() {
            return Err("non-finite macro input capacitance".into());
        }
        let Some((output, load)) = load else {
            return Ok(point);
        };
        point.energy = energy - (dc[i].total * mid + dc[j].total * (end - mid));
        let vout = m.supplies[m.pins[output].rail].1;
        let from = dc[i].levels[output];
        let to = dc[j].levels[output];
        if (wave.last().unwrap().1 / vout - to).abs() > 0.01 {
            return Err(Exit::Inconclusive.error("unsettled macro output"));
        }
        if (from - to).abs() > 0.01 {
            if (from - to).abs() < 0.99 {
                return Err("incomplete macro output swing".into());
            }
            let rise = to > from;
            let cross = |f: f64| crossing(&wave, vout * f, rise).ok_or("missing macro crossing");
            // A low switching threshold can put the output midpoint first.
            point.delay = cross(0.5)? - mid;
            point.slew = (cross(s.hi)? - cross(s.lo)?).abs() / s.derate;
            if rise {
                point.energy -= load * vout * (wave.last().unwrap().1 - wave[0].1);
            }
        }
        Ok(point)
    }
    fn point(&mut self, arc: Arc, up: bool, hidden: bool, slew: f64, load: f64) -> Result<Sample> {
        let pair = if up {
            (arc.before, arc.after)
        } else {
            (arc.after, arc.before)
        };
        if !hidden {
            return self.sample(arc.input, pair, slew, Some((arc.output, load)), 1., 1.);
        }
        let s = self.s;
        let v = self.m.supplies[self.m.pins[arc.input].rail].1;
        for refine in [1., 2.] {
            let mut run =
                |load, w| self.sample(arc.input, pair, slew, Some((arc.output, load)), w, refine);
            let mut a = run(load, 1.)?;
            let b = run(*s.loads.last().unwrap(), 1.)?;
            let ext = run(load, 1.5)?;
            a.radius = 0.5 * (a.energy - b.energy).abs() + (a.energy - ext.energy).abs();
            a.energy = (a.energy + b.energy) * 0.5;
            if a.radius <= 0.03 * a.energy.abs().max(0.02 * a.cap * v * v) {
                return Ok(a);
            }
        }
        Err(Exit::Inconclusive.error("macro hidden energy depends on window or load"))
    }
}

fn model(
    s: &Spec,
    m: &MacroSpec,
    deck: &LoadedDeck,
    dc: &[Dc],
    arc: Arc,
) -> Result<(Model, usize)> {
    let delta = dc[arc.after].levels[arc.output] - dc[arc.before].levels[arc.output];
    let hidden = delta.abs() <= 0.01;
    let loads = if hidden { &s.loads[..1] } else { &s.loads };
    let mut jobs = vec![];
    for rise in [true, false] {
        let up = if hidden || delta > 0. { rise } else { !rise };
        for &slew in &s.slews {
            for &load in loads {
                jobs.push((up, slew, load));
            }
        }
    }
    let (mut rise, n) = engine::sweep_with(
        s,
        &m.name,
        &jobs,
        || {
            Ok(Bench {
                s,
                m,
                dc,
                deck,
                pristine: None,
                fallbacks: 0,
            })
        },
        |b, &(up, slew, load)| b.point(arc, up, hidden, slew, load),
        |b| b.fallbacks,
    )?;
    let fall = rise.split_off(rise.len() / 2);
    Ok((
        Model {
            arc,
            hidden,
            leakage: (dc[arc.before].total + dc[arc.after].total) * 0.5,
            samples: [rise, fall],
        },
        n,
    ))
}

pub(super) fn generate(s: &Spec, m: &MacroSpec) -> Result<Report> {
    crate::outcome::phase(Exit::Input);
    // Resistor coefficients and temper expressions bind during elaboration.
    // Use the same elaborated deck for DC and every transient worker.
    let mut flags = BTreeMap::new();
    if let Some(t) = m.temp {
        flags.insert("--temp".to_owned(), t.to_string());
    }
    let deck = crate::deck::load_deck(s.deck.as_ref().unwrap(), &flags)?;
    super::extract::require_dc_start(&deck, "Liberty")?;
    let temp = deck
        .options
        .get("temp")
        .map(|t| number(t))
        .transpose()?
        .unwrap_or(27.);
    if m.temp.is_some_and(|t| t != temp) {
        return Err(Exit::Input.error("deck temperature conflicts with macro nom_temperature"));
    }
    crate::outcome::phase(Exit::Exec);
    let mut report = Report::default();
    let mut dc = vec![];
    for (i, bits) in m.states.iter().enumerate() {
        let d = m.dc(&deck, i, 1.)?;
        let fine = m.dc(&deck, i, 0.1)?;
        if ![d.total, d.inputs, fine.total]
            .iter()
            .chain(&d.levels)
            .all(|x| x.is_finite())
        {
            return Err("non-finite macro operating point".into());
        }
        let radius = (fine.total - d.total).abs();
        if radius > 0.01 * d.total.abs() {
            report.checks.check(
                Exit::Inconclusive,
                format!(
                    "gmin dominated state {bits}: {} vs {} W",
                    d.total, fine.total
                ),
            );
        }
        report
            .checks
            .limit(s.max_leakage, d.total, radius, "leakage W");
        report.audit.push(format!(r#"{{"state":"{bits}","leakage_w":{:?},"input_w":{:?},"rail_w":{:?},"reduced_gmin_w":{:?}}}"#,d.total,d.inputs,d.rails,fine.total));
        report.leakage.push(d.total);
        dc.push(d);
    }
    let mut models = vec![];
    for &a in &m.arcs {
        let (model, n) = model(s, m, &deck, &dc, a)?;
        report.fallbacks += n;
        if model.hidden {
            for sample in model.samples.iter().flatten() {
                report
                    .checks
                    .limit(s.max_hidden, sample.energy, sample.radius, "hidden J");
            }
        }
        models.push(model);
    }
    if s.max_hidden.is_some() && !models.iter().any(|model| model.hidden) {
        return Err(Exit::Input.error("max_hidden_j requires a hidden arc with unchanged output"));
    }
    if s.min_slack.is_some() && models.iter().all(|model| model.hidden) {
        return Err(Exit::Input.error("slack requires a switching arc"));
    }
    let states = m
        .states
        .iter()
        .enumerate()
        .map(|(i, bits)| (bits.as_str(), i))
        .collect();
    let mut bench = Bench {
        s,
        m,
        deck: &deck,
        pristine: None,
        fallbacks: 0,
        dc: &dc,
    };
    let mut out = liberty::library(s, &s.slews, &s.loads);
    writeln!(out, "  nom_temperature : {temp};\n  voltage_map (vss, 0);")?;
    for (name, v) in &m.supplies {
        writeln!(out, "  voltage_map ({name}, {v});")?;
    }
    writeln!(out,"  cell ({}) {{\n    is_macro_cell : true;\n    pg_pin (vss) {{ voltage_name : vss; pg_type : primary_ground; }}",m.name)?;
    for (name, _) in &m.supplies {
        writeln!(
            out,
            "    pg_pin ({name}) {{ voltage_name : {name}; pg_type : primary_power; }}"
        )?;
    }
    writeln!(
        out,
        "    cell_leakage_power : {:.14e};",
        dc.iter().map(|d| d.total).sum::<f64>() * 1e9 / dc.len() as f64
    )?;
    for (i, d) in dc.iter().enumerate() {
        let when = attribute(m.condition(i, None));
        for ((rail, _), power) in m.supplies.iter().zip(&d.rails) {
            writeln!(
                out,
                "    leakage_power () {{ related_pg_pin : \"{rail}\";{when} value : {:.14e}; }}",
                power * 1e9
            )?;
        }
    }
    for (i, p) in m.pins.iter().enumerate() {
        let rail = &m.supplies[p.rail].0;
        writeln!(out,"    pin ({}) {{ direction : {}; related_power_pin : \"{rail}\"; related_ground_pin : \"vss\";",p.name,if p.output{"output"}else{"input"})?;
        if p.output && !m.arcs.is_empty() {
            if dc.iter().any(|d| d.levels[i].min(1. - d.levels[i]) > 0.01) {
                return Err("incomplete macro output swing".into());
            }
            let terms = dc
                .iter()
                .enumerate()
                .filter(|(_, d)| d.levels[i] > 0.5)
                .map(|(j, _)| format!("({})", m.condition(j, None)))
                .collect::<Vec<_>>();
            writeln!(
                out,
                "      function : \"{}\";",
                if terms.is_empty() {
                    "0".into()
                } else {
                    terms.join(" | ")
                }
            )?;
        } else if !p.output {
            let measured = models
                .iter()
                .filter(|model| model.arc.input == i)
                .flat_map(|model| model.samples.iter().flatten())
                .map(|pt| pt.cap)
                .reduce(f64::max);
            let cap = match measured {
                Some(cap) => Some(cap),
                None => bench.input_capacitance(i, &states)?,
            };
            if let Some(cap) = cap {
                if s.audit {
                    report.pin_charges.push(super::pin_charge(
                        &m.name,
                        &p.name,
                        cap * m.supplies[p.rail].1,
                    ));
                }
                writeln!(out, "      capacitance : {:.14e};", cap * 1e12)?;
            } else {
                report.warnings.push(format!(
                    "macro {} input {} capacitance omitted because no declared state pair toggles only this pin",
                    m.name, p.name
                ));
            }
        }
        for model in &models {
            let a = model.arc;
            let owner = if model.hidden { a.input } else { a.output };
            if i != owner {
                continue;
            }
            let mut attr = attribute(m.condition(a.before, Some(a.input)));
            if !model.hidden {
                write!(attr, " related_pin : \"{}\";", m.pins[a.input].name)?;
                let sense = if dc[a.after].levels[i] > dc[a.before].levels[i] {
                    "positive_unate"
                } else {
                    "negative_unate"
                };
                writeln!(out, "      timing () {{{attr} timing_sense : {sense};")?;
                for (edge, grid) in ["rise", "fall"].into_iter().zip(&model.samples) {
                    liberty::table(
                        &mut out,
                        &format!("cell_{edge}"),
                        "delay",
                        s.loads.len(),
                        grid.iter().map(|x| x.delay * 1e9),
                    );
                    liberty::table(
                        &mut out,
                        &format!("{edge}_transition"),
                        "delay",
                        s.loads.len(),
                        grid.iter().map(|x| x.slew * 1e9),
                    );
                }
                out.push_str("      }\n");
            }
            writeln!(
                out,
                "      internal_power () {{{attr} related_pg_pin : \"{rail}\";"
            )?;
            let (template, cols) = if model.hidden {
                ("passive", s.slews.len())
            } else {
                ("energy", s.loads.len())
            };
            for (edge, grid) in ["rise", "fall"].into_iter().zip(&model.samples) {
                liberty::table(
                    &mut out,
                    &format!("{edge}_power"),
                    template,
                    cols,
                    grid.iter().map(|x| x.energy * 1e12),
                );
                if s.audit {
                    for pt in grid {
                        report.audit.push(format!(r#"{{"pin":"{}","edge":"{edge}","delay_s":{:?},"slew_s":{:?},"energy":{:?}}}"#,p.name,pt.delay,pt.slew,pt.energy));
                    }
                }
            }
            out.push_str("      }\n");
        }
        out.push_str("    }\n");
    }
    out.push_str("  }\n}\n");
    report.text = out;
    report.models = models;
    Ok(report)
}
fn attribute(condition: String) -> String {
    if condition.is_empty() {
        String::new()
    } else {
        format!(" when : \"{condition}\";")
    }
}
