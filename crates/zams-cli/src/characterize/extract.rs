//! Static CMOS extraction from the same expanded devices used for timing.
//! A bit in a u64 represents one complete primary-input assignment. Bit i
//! of the assignment is the i-th input in the formal terminal list.
use super::{power::PowerMode, spec::identifier, Result, Spec};
use crate::{
    cards::{split, Cards, Include},
    deck::{apply_overrides, load_inputs, DeckPlan, LoadedDeck},
    front,
    outcome::CodedError,
    Exit,
};
use std::collections::{BTreeMap, BTreeSet};
use zams_osdi::mos::{is_bsim4, is_psp103};
use zams_solve::{SourceLine, SpiceLine};

pub(super) struct Extracted {
    pub name: String,
    pub pins: Vec<String>,
    pub output: String,
    pub truth: u64,
    pub function: String,
    pub deck: LoadedDeck,
}

struct Definition<'a> {
    name: &'a str,
    origin: SourceLine,
    pins: Vec<String>,
}

impl Definition<'_> {
    fn error(
        &self,
        code: &'static str,
        detail: impl std::fmt::Display,
    ) -> Box<dyn std::error::Error> {
        Box::new(CodedError {
            exit: Exit::Input,
            code,
            file: self.origin.file.display().to_string(),
            line: Some(self.origin.line),
            object: self.name.to_owned(),
            hint: "use a fully driven, acyclic static CMOS subcircuit",
            message: format!(".subckt {}: {detail}", self.name),
        })
    }

    fn topology(&self, detail: impl std::fmt::Display) -> Box<dyn std::error::Error> {
        self.error("CHAR_TOPOLOGY", detail)
    }

    // Keep formal spelling for Liberty, with canonical SPICE nodes in the
    // harness. The parser already checked terminal syntax and parameters.
    fn instance(&self) -> Result<(SpiceLine, Vec<&str>)> {
        let mut actuals = vec![];
        let mut signals = vec![];
        for pin in &self.pins {
            let node = pin.to_ascii_lowercase();
            actuals.push(match node.as_str() {
                "vdd" | "vcc" | "vpwr" => "vdd".to_string(),
                "vss" | "gnd" | "vgnd" | "0" => "0".to_string(),
                _ => {
                    identifier(pin)?;
                    signals.push(pin.as_str());
                    node
                }
            });
        }
        if actuals.iter().filter(|n| *n == "vdd").count() != 1
            || actuals.iter().filter(|n| *n == "0").count() > 1
        {
            return Err(self.topology("expected one VDD and one VSS (or global 0)"));
        }
        Ok((
            SpiceLine {
                text: format!("xchar {} {}", actuals.join(" "), self.name),
                source: Some(self.origin.clone()),
            },
            signals,
        ))
    }
}

// Read model files as includes, so .lib selection, relative paths and
// continuations follow the ordinary SPICE reader. Apply temperature before
// elaboration so parameter expressions see the same point as the stamps.
fn cards(s: &Spec) -> Result<Cards> {
    let path = s.deck.as_ref().ok_or("missing subcircuit netlist")?;
    let (mut cards, _) = load_inputs(path, &Default::default(), false, None)?;
    cards.materialize_runs();
    if let Some(corner) = &s.corner {
        if let Some(model) = &corner.model {
            let model = crate::source_text::canonicalize_input(model)?;
            let file = model
                .to_str()
                .filter(|v| !v.contains('"'))
                .ok_or("invalid model path")?;
            let directive = if let Some(section) = &corner.section {
                format!(".lib \"{file}\" {section}")
            } else {
                format!(".include \"{file}\"")
            };
            let origin = SourceLine {
                file: path.as_path().into(),
                line: 1,
            };
            let include = Include::resolve(&directive, &origin)?;
            let mut selected = Cards::included(&include, &mut cards.preloaded, &mut cards.replay)?;
            selected.materialize_runs();
            cards.inputs.extend(selected.inputs);
            cards.lines.splice(..0, selected.lines);
        }
        apply_overrides(
            &mut cards,
            &BTreeMap::from([("--temp".to_owned(), corner.temp_c.to_string())]),
        )?;
    }
    Ok(cards)
}

fn elaborate(cards: &Cards, s: &Spec) -> Result<LoadedDeck> {
    let flags = Default::default();
    let plan = DeckPlan::new(cards, &flags, None)?;
    if plan.template.point_count() != 1 {
        return Err("characterization requires a single deck point per corner".into());
    }
    let deck = plan.point(0, &plan.models)?;
    if let Some(corner) = &s.corner {
        if deck.options.get("temp").and_then(|v| v.parse().ok()) != Some(corner.temp_c) {
            return Err(format!("conflicting temperature in corner {}", corner.name).into());
        }
    }
    Ok(deck)
}

pub(super) fn require_dc_start(deck: &LoadedDeck, format: &str) -> Result<()> {
    if !deck.ic.is_empty() {
        return Err(Exit::Input.error(format!(
            "{format} characterization requires DC initialization. Remove .ic cards from the netlist"
        )));
    }
    Ok(())
}

pub(super) fn prepare(s: &Spec, mode: PowerMode) -> Result<(Vec<Extracted>, Option<LoadedDeck>)> {
    let (cells, wrapper) = select(s).map_err(crate::outcome::input_source)?;
    // Elaborating the flat --power test bench is part of execution. Bare
    // subcircuit extraction and corner selection are input validation.
    let deck = wrapper
        .map(|cards| elaborate(&cards, s))
        .transpose()
        .map_err(|error| {
            if mode != PowerMode::Legacy && s.corner.is_none() {
                crate::outcome::execution(error)
            } else {
                crate::outcome::input_source(error)
            }
        })?;
    if let Some(deck) = &deck {
        require_dc_start(deck, "Liberty")?;
    }
    Ok((cells, deck))
}

// A legacy named cell with a top-level wrapper retains its pin contract.
// A bare definition (including one named like a template) is always extracted.
fn select(s: &Spec) -> Result<(Vec<Extracted>, Option<Cards>)> {
    if s.deck.is_none() {
        return Ok(Default::default());
    }
    let mut cards = cards(s)?;
    if s.subckts.is_empty() && !cards.spectre.is_empty() {
        return Ok((vec![], Some(cards)));
    }
    let mut roots = BTreeMap::new();
    let mut duplicates = BTreeSet::new();
    let mut depth = 0;
    let mut wrapper = false;
    for line in cards.spice_lines()? {
        let (cmd, args) = split(&line.text);
        if cmd.eq_ignore_ascii_case(".subckt") {
            if depth == 0 {
                let name = front::subckt_name(args);
                let key = name.to_ascii_lowercase();
                if roots.insert(key.clone(), line.clone()).is_some() {
                    duplicates.insert(key);
                }
            }
            depth += 1;
        } else if cmd.eq_ignore_ascii_case(".ends") {
            depth -= 1;
        } else if depth == 0 && !cmd.starts_with('.') && !cmd.eq_ignore_ascii_case("pre_osdi") {
            wrapper = true;
        }
    }
    if wrapper && !s.subckts.is_empty() {
        return Err("expected bare .subckt definitions without top-level devices".into());
    }
    if s.subckts.is_empty()
        && (wrapper || !roots.contains_key(&s.cells[0].name.to_ascii_lowercase()))
    {
        return Ok((vec![], Some(cards)));
    }
    let mut extracted = vec![];
    for name in s
        .subckts
        .iter()
        .map(String::as_str)
        .chain(s.cells.iter().map(|c| c.name))
    {
        let key = name.to_ascii_lowercase();
        if duplicates.contains(&key) {
            return Err(format!("ambiguous duplicate .subckt {name}").into());
        }
        let line = roots
            .get(&key)
            .ok_or_else(|| format!("missing .subckt {name}"))?;
        let args = split(&line.text).1;
        let header = &args[front::subckt_name(args).len()..];
        let (ports, _) = front::checked_header(header)?;
        let pins = front::comma_fields(header)?
            .into_iter()
            .flat_map(front::terminal_fields)
            .take(ports.len())
            .map(str::to_owned)
            .collect::<Vec<_>>();
        if !pins.iter().map(|p| p.to_ascii_lowercase()).eq(ports) {
            return Err(format!("ambiguous .subckt {name} terminal list").into());
        }
        let def = Definition {
            name,
            origin: line.source.clone().ok_or("missing subcircuit source")?,
            pins,
        };
        let (instance, signals) = def.instance()?;
        cards.lines.push(instance);
        let deck = elaborate(&cards, s)?;
        cards.lines.pop();
        let (pins, output, truth) = analyze(&def, &signals, &deck)?;
        let function = expression(&pins, truth);
        extracted.push(Extracted {
            name: name.into(),
            pins,
            output,
            truth,
            function,
            deck,
        });
    }
    Ok((extracted, None))
}

#[derive(Clone, Copy)]
struct Switch<'a> {
    to: &'a str,
    gate: &'a str,
    pmos: bool,
}
type Graph<'a> = BTreeMap<&'a str, Vec<Switch<'a>>>;
type Levels<'a> = BTreeMap<&'a str, u64>;

fn rail(n: &str) -> bool {
    matches!(n, "0" | "vdd")
}

fn is_pmos(kind: char, model: &zams_solve::ModelCard) -> Option<bool> {
    match (kind, model.model_type.as_str()) {
        ('m', "pmos" | "__cli_pmos1") => Some(true),
        ('m', "nmos" | "__cli_nmos1") => Some(false),
        // Level routing replaces NMOS/PMOS with the descriptor name and
        // records the polarity in TYPE. Only accept known D/G/S/B models.
        ('m' | 'n', name) if is_bsim4(name) || is_psp103(name) => {
            match model.numeric.iter().rev().find(|(k, _)| k == "type")?.1 {
                -1. => Some(true),
                1. => Some(false),
                _ => None,
            }
        }
        _ => None,
    }
}

fn analyze(
    def: &Definition,
    signals: &[&str],
    deck: &LoadedDeck,
) -> Result<(Vec<String>, String, u64)> {
    require_dc_start(deck, "Liberty").map_err(|e| def.topology(e))?;
    if !deck.extra.is_empty()
        || !deck.typed.is_empty()
        || !deck.nports.is_empty()
        || !deck.rf.ports.is_empty()
        || !deck.rf.lines.is_empty()
        || !deck.capacitor_ic.is_empty()
        || deck.uic
    {
        return Err(def.topology("unsupported devices or initial state"));
    }
    let mut graph = Graph::new();
    let mut controls = BTreeSet::new();
    for e in deck.elements() {
        if e.kind == 'c' {
            // A parasitic capacitor supplies no DC path.
            continue;
        }
        let [d, g, s, b] = e.nodes.as_slice() else {
            return Err(def.topology(format!("unsupported device {}", e.name)));
        };
        let pmos = e
            .args
            .first()
            .and_then(|m| deck.models.get(m))
            .and_then(|model| is_pmos(e.kind, model))
            .ok_or_else(|| def.topology(format!("unknown MOS polarity for {}", e.name)))?;
        let supply = if pmos { "vdd" } else { "0" };
        if b != supply || d == s || [d, s].iter().any(|n| rail(n) && *n != supply) {
            return Err(def.topology(format!("invalid channel or body connection at {}", e.name)));
        }
        for (from, to) in [(d, s), (s, d)] {
            if !rail(from) {
                graph
                    .entry(from)
                    .or_default()
                    .push(Switch { to, gate: g, pmos });
            }
        }
        controls.insert(g.as_str());
    }
    let mut inputs = vec![];
    let mut outputs = vec![];
    let mut unused = None;
    for &pin in signals {
        let node = pin.to_ascii_lowercase();
        if graph.contains_key(node.as_str()) {
            outputs.push(pin);
        } else if controls.contains(node.as_str()) {
            inputs.push(pin.to_string());
        } else {
            unused = Some(pin);
        }
    }
    if outputs.is_empty() {
        return Err(def.error("CHAR_FLOATING", "no driven output terminal"));
    }
    let [output] = outputs.as_slice() else {
        return Err(
            def.topology("expected one static output, no transmission or bidirectional pins")
        );
    };
    if inputs.len() > 6 {
        return Err(def.topology("expected one through six gate inputs"));
    }
    let output_node = output.to_ascii_lowercase();
    let count = 1 << inputs.len();
    let all = u64::MAX >> (64 - count);
    let mut levels = Levels::from([("vdd", all), ("0", 0)]);
    let names = inputs
        .iter()
        .map(|s| s.to_ascii_lowercase())
        .collect::<Vec<_>>();
    for (i, pin) in names.iter().enumerate() {
        let bits = (0..count)
            .filter(|m| m & (1 << i) != 0)
            .fold(0, |v, m| v | 1 << m);
        levels.insert(pin, bits);
    }

    // Cutting both supply rails must leave one driven logic node per
    // diffusion component. Stack midpoints can float, gate drives cannot.
    controls.insert(&output_node);
    let mut stages = BTreeMap::new();
    let mut visited = BTreeSet::new();
    for &root in controls.iter().filter(|n| !levels.contains_key(**n)) {
        let mut pending = vec![root];
        let mut gates = BTreeSet::new();
        while let Some(node) = pending.pop() {
            if !visited.insert(node) {
                continue;
            }
            let edges = graph
                .get(node)
                .ok_or_else(|| def.error("CHAR_FLOATING", format!("floating gate {node}")))?;
            for e in edges {
                if node != root && (controls.contains(node) || e.pmos != edges[0].pmos) {
                    return Err(def.topology(format!("pass network or mixed diffusion at {node}")));
                }
                gates.insert(e.gate);
                if !rail(e.to) {
                    pending.push(e.to);
                }
            }
        }
        stages.insert(root, gates);
    }
    if visited.len() != graph.len() {
        return Err(def.topology("unrecognized disconnected diffusion network"));
    }

    // Compute a fixed point in stage order. A controlling input must be
    // resolved even on a branch masked by another transistor, so feedback
    // cannot masquerade as a combinational don't-care.
    while !stages.is_empty() {
        let before = stages.len();
        for (&node, gates) in &stages {
            if levels.contains_key(node) || !gates.iter().all(|n| levels.contains_key(n)) {
                continue;
            }
            let (high, low) = reach(&graph, node, &levels, all);
            for (bad, code, cause) in [
                (high & low, "CHAR_CONTENTION", "VDD-to-VSS contention"),
                (all & !(high | low), "CHAR_FLOATING", "floating output"),
            ] {
                if bad != 0 {
                    return Err(def.error(
                        code,
                        format!("{cause} at {node}, input mask {}", bad.trailing_zeros()),
                    ));
                }
            }
            levels.insert(node, high);
        }
        stages.retain(|n, _| !levels.contains_key(n));
        if stages.len() == before {
            return Err(def.error(
                "CHAR_CYCLE",
                format!(
                    "cyclic combinational loop at {}",
                    stages.keys().next().unwrap()
                ),
            ));
        }
    }
    if let Some(pin) = unused {
        return Err(def.error("CHAR_FLOATING", format!("floating terminal {pin}")));
    }
    if inputs.is_empty() {
        return Err(def.topology("expected at least one gate input"));
    }
    Ok((inputs, output.to_string(), levels[output_node.as_str()]))
}

// Flood outward through enabled channels in either source/drain orientation.
// Union at a join and intersection in series work on all vectors in parallel.
fn reach<'a>(graph: &Graph<'a>, root: &'a str, levels: &Levels, all: u64) -> (u64, u64) {
    let mut reached = Levels::from([(root, all)]);
    let mut queue = vec![root];
    while let Some(node) = queue.pop() {
        let here = reached[node];
        for e in &graph[node] {
            let gate = levels[e.gate];
            let next = here & if e.pmos { !gate } else { gate };
            let seen = reached.entry(e.to).or_default();
            if next & !*seen != 0 {
                *seen |= next;
                if !rail(e.to) {
                    queue.push(e.to);
                }
            }
        }
    }
    (
        reached.get("vdd").copied().unwrap_or(0),
        reached.get("0").copied().unwrap_or(0),
    )
}

fn expression(pins: &[String], truth: u64) -> String {
    // Shannon expansion removes insensitive inputs and constant branches.
    let Some((pin, rest)) = pins.split_last() else {
        return truth.to_string();
    };
    let half = 1 << rest.len();
    let lo = truth & ((1u64 << half) - 1);
    let hi = truth >> half;
    if lo == hi {
        return expression(rest, lo);
    }
    let a = expression(rest, lo);
    let b = expression(rest, hi);
    match (a.as_str(), b.as_str()) {
        ("0", "1") => pin.clone(),
        ("1", "0") => format!("!{pin}"),
        ("0", _) => format!("({b} & {pin})"),
        ("1", _) => format!("({b} | !{pin})"),
        (_, "0") => format!("({a} & !{pin})"),
        (_, "1") => format!("({a} | {pin})"),
        _ => format!("(({a} & !{pin}) | ({b} & {pin}))"),
    }
}
