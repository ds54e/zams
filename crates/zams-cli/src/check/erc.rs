//! Electrical rule checks over elaborated devices and accepted transient steps.
mod gth;
mod ports;

use crate::{
    deck,
    devices::{Control, Extra},
    inventory::{self, Part, Stamp},
    outcome::{self, Check, Exit, Located},
    Result,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Write,
    path::Path,
};
use zams_solve::{
    voltage, Circuit, ConstraintAnalysis, DenseStep, MosType, SourceLine, TerminalCaps,
};

const DEFAULT_RULES: [&str; 8] = [
    "floating_gate",
    "level_shifter",
    "bulk_diode",
    "dyn_highz",
    "dyn_dcpath",
    "dyn_floatdcpath",
    "dyn_nodecap",
    "slew",
];
const GATE: usize = 0;
const LEVEL: usize = 1;
const BULK: usize = 2;
const HIGHZ: usize = 3;
const PATH: usize = 4;
const FLOAT_PATH: usize = 5;
const CAP: usize = 6;
const SLEW: usize = 7;
struct Limits {
    g: f64,
    i: f64,
    t: f64,
    cap: [f64; 2],
    slew: [f64; 2],
    vdd: f64,
    node: Option<String>,
}
struct Report {
    rules: BTreeMap<usize, Check>,
    hits: BTreeMap<(usize, String), Check>,
}

// TwoDiff represents the exact difference as the rounded value and its tail.
fn two_diff(a: f64, b: f64) -> (f64, f64) {
    let diff = a - b;
    let back = a - diff;
    (diff, (a - (diff + back)) + (back - b))
}

fn voltage_exceeds(a: f64, b: f64, limit: f64) -> bool {
    let (diff, tail) = two_diff(a, b);
    if (diff, tail) <= (limit, 0.) {
        return false;
    }
    // Decimal inputs can round in opposite directions even when subtraction
    // is exact (1.8 - 1.4 vs 0.4). Only check for a decimal tie when the
    // input rounding intervals overlap the limit.
    if !diff.is_finite() || a.next_down() - b.next_up() > limit.next_up() {
        return true;
    }
    // Align the shortest round-trip decimals and require exact equality.
    let terms = [a, -b, -limit].map(|v| {
        let (digits, power) = crate::numeric::decimal(&format!("{:e}", v.abs())).unwrap();
        let n = digits.parse::<i128>().unwrap();
        (if v < 0. { -n } else { n }, power)
    });
    let scale = terms.iter().map(|&(_, power)| power).min().unwrap();
    terms.into_iter().try_fold(0i128, |sum, (n, power)| {
        let factor = 10i128.checked_pow((power - scale) as u32)?;
        sum.checked_add(n.checked_mul(factor)?)
    }) != Some(0)
}

impl Report {
    fn unknown(&mut self, rule: usize, why: &str) {
        if let Some(check) = self.rules.get_mut(&rule) {
            check.exit = check.exit.merge(Exit::Inconclusive);
            if check.reason.is_none() {
                check.reason = Some(why.into());
            }
        }
    }
    fn missing(&mut self, rule: usize, p: &Part, quantity: &str) {
        if !self.rules.contains_key(&rule) {
            return;
        }
        let message = format!("{} lacks {quantity} for {}", p.name, DEFAULT_RULES[rule]);
        if self.rules[&rule].reason.is_none() {
            outcome::report().diagnostic_at(
                DEFAULT_RULES[rule],
                "warning",
                Located::new(p.loc, p.name, None),
                &message,
            );
        }
        self.unknown(rule, &message);
    }
    fn conflict(&mut self, loc: Located<'_>, message: &str) {
        outcome::report().diagnostic_at("voltage_conflict", "warning", loc, message);
        for rule in GATE..=BULK {
            self.unknown(rule, message);
        }
    }
    fn fail(
        &mut self,
        rule: usize,
        object: &str,
        loc: Option<&SourceLine>,
        time: f64,
        measure: (f64, [f64; 2], &'static str),
    ) {
        self.violation(rule, object, loc, time, measure, None);
    }
    fn violation(
        &mut self,
        rule: usize,
        object: &str,
        loc: Option<&SourceLine>,
        time: f64,
        measure: (f64, [f64; 2], &'static str),
        witness: Option<(&gth::Witness, f64)>,
    ) {
        let Some(check) = self.rules.get_mut(&rule) else {
            return;
        };
        check.exit = Exit::Fail;
        let (value, [min, max], unit) = measure;
        let key = (rule, object.to_owned());
        if self.hits.contains_key(&key) {
            return;
        }
        let mut hit = Check::new(
            format!("{}({object})", DEFAULT_RULES[rule]),
            DEFAULT_RULES[rule],
            Exit::Fail,
        );
        hit.t_s = Some(time);
        hit.object = Some(object.into());
        hit.value = Some(value);
        hit.min = min.is_finite().then_some(min);
        hit.max = max.is_finite().then_some(max);
        hit.margin = Some((value - min).min(max - value));
        hit.unit = Some(unit);
        let detail = if let Some((w, dwell)) = witness {
            hit.dwell = Some(dwell);
            format!("{}, duration {dwell:e} s", w.detail)
        } else {
            format!("{value:e} {unit}")
        };
        let msg = format!(
            "{} on {object} at {time:e} s ({detail})",
            DEFAULT_RULES[rule]
        );
        outcome::report().diagnostic_at(
            DEFAULT_RULES[rule],
            "error",
            Located::new(loc, object, Some(time)),
            &msg,
        );
        hit.reason = Some(msg);
        self.hits.insert(key, hit);
    }
    fn slew_interval(
        &mut self,
        parts: &[Part],
        name: &str,
        start: f64,
        end: f64,
        bounds: [f64; 2],
        complete: bool,
    ) {
        let (duration, tail) = two_diff(end, start);
        // A jump crosses both thresholds at one instant. Only distinct
        // crossing times have independent rounding errors.
        let roundoff = if start == end {
            0.
        } else {
            ((end.next_up() - end) + (start.next_up() - start)) * 0.5
        };
        if (duration - bounds[1]) + tail > roundoff
            || complete && (bounds[0] - duration) - tail > roundoff
        {
            self.fail(
                SLEW,
                name,
                origin(parts, name),
                start,
                (duration, bounds, "s"),
            );
        } else if !complete {
            self.unknown(
                SLEW,
                &format!("Incomplete transition on {name} during .tran"),
            );
        }
    }

    fn finish(self) -> Result<()> {
        outcome::field("violations", self.hits.len().to_string());
        for c in self.rules.into_values().chain(self.hits.into_values()) {
            if !outcome::json() {
                writeln!(
                    outcome::stdout(),
                    "{} {} {}",
                    c.exit.status(true),
                    c.name,
                    c.reason.as_deref().unwrap_or("")
                )?;
            }
            outcome::check(c);
        }
        Ok(())
    }
}

// Check the expanded instance, before an invalid dimension can be reported
// as a missing BSIM4 provider. Leave external model conventions to OSDI.
fn check_geometry(deck: &deck::LoadedDeck) -> Result<()> {
    for e in deck.elements() {
        let Some((name, args)) = e.args.split_first() else {
            continue;
        };
        if !(deck.builtin_bsim4_instance(e)
            || e.kind == 'm' && deck.models.get(name).is_some_and(|m| m.is_mos1()))
        {
            continue;
        }
        // BSIM4 uses the last assignment for each instance parameter.
        for key in ["w", "l"] {
            let Some([_, value]) = args.as_chunks::<2>().0.iter().rfind(|[k, _]| k == key) else {
                continue;
            };
            if crate::expr::scalar(value).is_ok_and(|v| v <= 0.) {
                let message = format!(
                    "{}: MOS geometry requires positive {key}, got {key}={value}",
                    e.name
                );
                let Some(loc) = &e.location else {
                    return Err(message.into());
                };
                return Err(Box::new(outcome::CodedError {
                    exit: Exit::Input,
                    code: "INPUT",
                    file: loc.file.display().to_string(),
                    line: Some(loc.line),
                    object: e.name.clone(),
                    hint: "Check the expanded width and length.",
                    message,
                }));
            }
        }
    }
    Ok(())
}

// Use the same terminal spellings and resistance values as the extraction
// stamp. SPEF zero-ohm aliases have already been merged into the endpoints.
struct Wire<'a> {
    name: String,
    loc: Option<SourceLine>,
    pins: [&'a str; 2],
    ohms: f64,
}

fn extracted_wires(deck: &deck::LoadedDeck) -> Result<Vec<Wire<'_>>> {
    let Some(rc) = &deck.parasitics else {
        return Ok(Vec::new());
    };
    let mut records = rc.wires.iter().flat_map(|map| {
        let file = std::sync::Arc::<Path>::from(Path::new(&map.file));
        map.records
            .iter()
            .filter(|r| r.kind == "R" && r.nominal_value > 0. && r.endpoints.0 != r.endpoints.1)
            .map(move |r| (r, file.clone()))
    });
    let mut wires = Vec::new();
    for (p, n, ohms) in rc.resistances().filter(|(p, n, _)| p != n) {
        let (name, loc) = if rc.wires.is_some() && ohms != 0. {
            let (r, file) = records.next().ok_or("missing extracted resistor record")?;
            let line = usize::try_from(r.line)?;
            (
                format!("{}/{}", r.net_name, r.segment_id),
                Some(SourceLine { file, line }),
            )
        } else {
            // Collapsed wires and boundary ties have no unique source segment.
            (format!("r__zams_parasitic_{}", wires.len()), None)
        };
        wires.push(Wire {
            name,
            loc,
            pins: [p, n],
            ohms,
        });
    }
    Ok(wires)
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let mut ignored = Vec::new();
    let Some(f) = crate::parse_flags_with_inputs(
        args,
        &[
            "--erc",
            "--netlist",
            "--rules",
            "--ignore-port",
            "--rule",
            "--threads",
            "--osdi",
            "--json",
            "--parasitics",
            "--g-min",
            "--i-min",
            "--t-min",
            "--cap-min",
            "--cap-max",
            "--slew-min",
            "--slew-max",
            "--node",
            "--vdd",
        ],
        |flag, pattern| {
            if flag == "--ignore-port" {
                ignored.push(pattern.to_owned());
                true
            } else {
                false
            }
        },
        |arg| {
            crate::DECK_GRAMMAR
                .positional("check --erc", arg)
                .ok_or_else(|| "missing deck".into())
        },
    )?
    else {
        writeln!(outcome::stdout(), "{}", super::HELP)?;
        return Ok(());
    };
    if f.contains_key("--rules") && f.contains_key("--rule") {
        return Err("use --rules once".into());
    }
    let mut report = Report {
        rules: BTreeMap::new(),
        hits: BTreeMap::new(),
    };
    let list = f
        .get("--rules")
        .or_else(|| f.get("--rule"))
        .cloned()
        .unwrap_or_else(|| DEFAULT_RULES.join(","));
    for selection in list.split(',') {
        let names = if selection == "pex_ports" {
            &ports::RULES[..]
        } else {
            std::slice::from_ref(&selection)
        };
        for &name in names {
            let i = DEFAULT_RULES
                .iter()
                .chain(&ports::RULES)
                .position(|v| *v == name)
                .ok_or_else(|| format!("unknown ERC rule {name}"))?;
            report.rules.insert(i, Check::new(name, "erc", Exit::Ok));
        }
    }
    let number = |key: &str, default: f64| -> Result<f64> {
        let v = f.get(key).map_or(Ok(default), |v| crate::number(key, v))?;
        if !v.is_finite() || v < 0. {
            return Err(format!("{key} requires a finite nonnegative value").into());
        }
        Ok(v)
    };
    let mut l = Limits {
        g: number("--g-min", 1e-9)?,
        i: number("--i-min", 1e-3)?,
        t: number("--t-min", 1e-9)?,
        cap: [number("--cap-min", 0.)?, number("--cap-max", 1e-9)?],
        slew: [number("--slew-min", 0.)?, number("--slew-max", 1e-8)?],
        vdd: number("--vdd", 0.)?,
        node: None,
    };
    if l.t * 0.5 == 0.
        || l.cap[1] < l.cap[0]
        || l.slew[1] < l.slew[0]
        || f.contains_key("--vdd") && l.vdd == 0.
    {
        return Err("invalid ERC duration, limits or supply".into());
    }
    let workers = crate::analysis::threads(&f)?;
    if outcome::json() {
        outcome::report().threads = Some(workers);
    }
    let path = Path::new(f.get("--netlist").ok_or("missing --netlist")?);
    outcome::phase(Exit::Input);
    if !ignored.is_empty() || report.rules.keys().any(|&i| i >= DEFAULT_RULES.len()) {
        ports::check(path, &ignored, &mut report)?;
        if report.rules.keys().all(|&i| i >= DEFAULT_RULES.len()) {
            return report.finish();
        }
    }
    let deck = if report.rules.range(BULK..=SLEW).next().is_some() {
        deck::load_transient_deck(path, &f)?
    } else {
        deck::load_deck(path, &f)?
    };
    check_geometry(&deck)?;
    crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
    let builder = deck.builder()?;
    let thresholds = builder.native_bsim4_thresholds();
    let c = deck.finish_circuit(builder)?;
    if c.initial().is_empty() {
        return Err("ERC requires circuit elements".into());
    }
    if let Some(name) = f.get("--node") {
        let name = deck.node_name(name)?.to_ascii_lowercase();
        if c.node(&name).is_none_or(|node| node == zams_solve::GROUND) {
            return Err("unknown ERC node".into());
        }
        l.node = Some(name);
    }
    c.set_osdi_workers(workers);
    let wires = extracted_wires(&deck)?;
    let mut parts = inventory::parts(&deck, Some(&c), thresholds.into_iter());
    // Only the ideal LTRA realization exposes a line branch. W-lines live
    // outside the primitive inventory ('w' there is a current switch).
    for p in &mut parts {
        if p.kind == 'o' && c.branch(p.name).is_some() {
            p.kind = 't';
        }
    }
    parts.extend(deck.rf.lines.iter().enumerate().map(|(i, line)| Part {
        name: &line.name,
        kind: if line.pins.len() == 4 && !line.lossy() {
            't'
        } else {
            'o'
        },
        pins: line.pins.iter().map(String::as_str).collect(),
        loc: line.origin.as_ref(),
        stamp: Stamp::Primitive(i),
        value: None,
        mos: None,
        law: None,
    }));
    parts.extend(wires.iter().enumerate().map(|(i, w)| Part {
        name: &w.name,
        kind: 'r',
        pins: w.pins.to_vec(),
        loc: w.loc.as_ref(),
        stamp: Stamp::Primitive(i),
        value: Some(w.ohms),
        mos: None,
        law: None,
    }));
    let mut rails = BTreeMap::from([("0", 0.)]);
    let mut domains = rails.clone();
    let mut swing_known = true;
    let mut reversed = vec![];
    for p in &parts {
        if p.kind != 'v' {
            continue;
        }
        let Some(v) = c.source_bias(p.name, 0., false) else {
            continue;
        };
        match *p.pins.as_slice() {
            [a, "0"] if a != "0" => {
                rails.insert(a, v);
                if let Some(high) = c.source_high(p.name).filter(|v| v.is_finite()) {
                    domains.insert(a, high);
                } else {
                    report.missing(LEVEL, p, "a finite high level");
                    swing_known = false;
                }
            }
            ["0", b] if b != "0" => {
                rails.insert(b, -v);
                if p.value.is_some() {
                    reversed.push((b, -v));
                }
            }
            _ => (),
        }
    }
    let bands = if report.rules.contains_key(&SLEW) {
        l.slew_reference(&parts, &c, &mut report)
    } else {
        if l.vdd == 0. && swing_known {
            l.vdd = domains.values().copied().fold(0., f64::max);
        }
        Vec::new()
    };
    domains.extend(reversed);
    if report.rules.keys().any(|&i| i <= BULK) {
        let analysis = if deck.uic {
            ConstraintAnalysis::Transient
        } else {
            ConstraintAnalysis::Dc
        };
        if let Some(conflict) = c.ideal_constraint_conflict(0., analysis) {
            // An inconsistent set of constraints has no unique bias. Never
            // grade the last source in the deck as if it were authoritative.
            // The solver lists terms in assembly order. Locate the warning
            // on the last conflicting declaration in the original deck.
            let mut last = conflict.terms.last();
            for p in &parts {
                if let Some(term) = conflict.terms.iter().find(|term| term.origin == p.name) {
                    last = Some(term);
                    for &pin in p.pins.iter().filter(|&&n| n != "0") {
                        rails.remove(pin);
                        domains.remove(pin);
                    }
                }
            }
            if let Some(term) = last {
                let loc = Located::new(term.location.as_ref(), &term.origin, Some(0.));
                report.conflict(loc, &conflict.to_string());
            }
        } else {
            check_jumpers(&parts, &c, deck.uic, &mut report);
        }
    }
    for (k, v) in [
        ("t_min", l.t),
        ("i_min", l.i),
        ("g_min", l.g),
        ("cap_min", l.cap[0]),
        ("cap_max", l.cap[1]),
        ("slew_min", l.slew[0]),
        ("slew_max", l.slew[1]),
        ("vdd", l.vdd),
        ("bulk_limit", 0.3),
    ] {
        outcome::field(k, crate::json_number(Some(v)));
    }
    static_checks(&parts, &deck, &c, &rails, domains, &mut report);
    let dynamic = report.rules.range(HIGHZ..=SLEW).next().is_some();
    let need_bias = parts.iter().any(|p| {
        p.kind == 'm'
            && p.pins
                .iter()
                .enumerate()
                .any(|(i, n)| i != 1 && !rails.contains_key(n))
    });
    if need_bias && report.rules.contains_key(&BULK) {
        let solved = c
            .worker_clone()
            .map_err(crate::outcome::execution)
            .and_then(|mut worker| {
                deck.resistances(&worker)?
                    .operating_point(&mut worker, 0., None, None)
            });
        match solved {
            Ok(x) => bulk_checks(
                &parts,
                0.,
                |s| c.node(s).map(|id| voltage(&x, id)),
                &mut report,
            ),
            Err(e) => report.unknown(BULK, &format!("No operating point: {e}")),
        }
    }
    let transient_bulk = deck.tran.is_some()
        && report.rules.contains_key(&BULK)
        && parts.iter().any(|p| p.kind == 'm');
    if dynamic || transient_bulk {
        let run = || -> Result<()> {
            let (_, mut stop) = deck.tran.ok_or("dynamic ERC requires a .tran trajectory")?;
            if report.rules.contains_key(&SLEW)
                && c.next_break(stop) == Some(stop.next_up())
                && pwl_jump_at_stop(&deck, stop)?
            {
                stop = stop.next_up();
            }
            let mut config = deck.transient_config()?;
            config.osdi_workers = workers;
            config.policy_inputs = crate::sim::deck_policy_inputs(&deck)?;
            config.observe_trajectory_hash = outcome::json();
            if stop < l.t {
                for i in HIGHZ..=FLOAT_PATH {
                    report.unknown(i, "The .tran interval is shorter than --t-min");
                }
            }
            config.max_step = config.max_step.min(l.t / 2.);
            config.initial_step = config.initial_step.min(config.max_step);
            outcome::field("max_step", crate::json_number(Some(config.max_step)));
            let resistance = deck.resistances(&c)?;
            let mut sim = crate::sim::start_transient(&deck, c, config, &resistance)?;
            let mut monitor = Monitor::new(&parts, &sim.circuit, &l, &mut report, bands);
            monitor.observe(&parts, &sim, None, &l, &mut report)?;
            while sim.time < stop {
                let before = (!monitor.bands.is_empty()).then(|| sim.x.clone());
                let (step, _) = sim.step(stop)?;
                resistance.check_endpoint(&sim, &step)?;
                if let Some(before) = before {
                    monitor.slew(&step, &before, &parts, &sim, &l, &mut report);
                }
                monitor.observe(&parts, &sim, Some(&step), &l, &mut report)?;
            }
            monitor.finish_slew(&sim, &parts, &l, &mut report);
            crate::sim::observe_run(&sim, 0)
        };
        if let Err(e) = run() {
            let first = if transient_bulk { BULK } else { HIGHZ };
            for i in first..DEFAULT_RULES.len() {
                report.unknown(i, &format!("No complete trajectory: {e}"));
            }
        }
    }
    report.finish()
}

// PWL stamps preserve coefficient rounding for replay, while .tran uses
// decimal scaling. Include a jump stamped one ulp late only when its bound
// time equals TSTOP. A genuinely later knot must stay outside the window.
fn pwl_jump_at_stop(deck: &deck::LoadedDeck, stop: f64) -> Result<bool> {
    for e in deck.elements() {
        let Some(zams_solve::Source::Pwl(points)) = e.pwl()? else {
            continue;
        };
        let first = points.partition_point(|&(t, _)| t <= stop);
        let end = points.partition_point(|&(t, _)| t <= stop.next_up());
        if end > first + 1 && points[first].1 != points[end - 1].1 {
            let time = e.args.iter().skip_while(|s| *s != "pwl").nth(1 + 2 * first);
            if time.is_some_and(|s| crate::expr::scalar(s).ok() == Some(stop)) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

type Graph<'a> = BTreeMap<&'a str, Vec<&'a str>>;

// Redundant zero-ohm branches have a numerical tie-break in the solver.
// Check their physical connectivity independently of the KVL witness.
fn check_jumpers(parts: &[Part], c: &Circuit, uic: bool, out: &mut Report) {
    let mut jumpers = parts
        .iter()
        .filter(|p| p.kind == 'r' && p.value == Some(0.) && p.pins.len() == 2)
        .peekable();
    if jumpers.peek().is_none() {
        return;
    }
    let mut links = Graph::new();
    let mut sources = BTreeMap::new();
    for p in parts {
        let &[a, b] = p.pins.as_slice() else { continue };
        match p.kind {
            'r' if p.value == Some(0.) => link(&mut links, a, b),
            'l' if !uic && p.value.is_some() => link(&mut links, a, b),
            'v' => match c.source_bias(p.name, 0., uic) {
                Some(0.) => link(&mut links, a, b),
                Some(v) => {
                    sources.entry(a).or_insert_with(Vec::new).push((b, v));
                    sources.entry(b).or_insert_with(Vec::new).push((a, -v));
                }
                None => (),
            },
            _ => (),
        }
    }
    let mut seen = BTreeSet::new();
    for p in jumpers {
        if seen.contains(p.pins[0]) {
            continue;
        }
        let nodes = reach(&links, [p.pins[0]]);
        let mut biases = BTreeMap::new();
        // Nonzero supply across a short, or two incompatible drives
        // relative to the same reference (usually ground).
        for &node in &nodes {
            for &(reference, v) in sources.get(node).into_iter().flatten() {
                if nodes.contains(reference)
                    || biases.insert(reference, v).is_some_and(|other| other != v)
                {
                    out.conflict(
                        Located::new(p.loc, p.name, Some(0.)),
                        &format!(
                            "{} shorts supply rails through {} and {}",
                            p.name, p.pins[0], p.pins[1]
                        ),
                    );
                    return;
                }
            }
        }
        seen.extend(nodes);
    }
}

fn reach<'a>(graph: &Graph<'a>, start: impl IntoIterator<Item = &'a str>) -> BTreeSet<&'a str> {
    reach_avoiding(graph, start, &BTreeSet::new())
}

fn reach_avoiding<'a>(
    graph: &Graph<'a>,
    start: impl IntoIterator<Item = &'a str>,
    rails: &BTreeSet<&str>,
) -> BTreeSet<&'a str> {
    reach_until(graph, start, rails).0
}

// Return the reachable nodes before the boundary and whether any path hit it.
fn reach_until<'a>(
    graph: &Graph<'a>,
    start: impl IntoIterator<Item = &'a str>,
    boundary: &BTreeSet<&str>,
) -> (BTreeSet<&'a str>, bool) {
    let mut todo: Vec<_> = start.into_iter().collect();
    let mut visited = BTreeSet::new();
    let mut hit = false;
    while let Some(node) = todo.pop() {
        if boundary.contains(node) {
            hit = true;
        } else if visited.insert(node) {
            if let Some(next) = graph.get(node) {
                todo.extend(next);
            }
        }
    }
    (visited, hit)
}
fn link<'a>(edges: &mut Graph<'a>, a: &'a str, b: &'a str) {
    edges.entry(a).or_default().push(b);
    edges.entry(b).or_default().push(a);
}

fn link_channels<'a>(
    graph: &mut Graph<'a>,
    rails: &BTreeSet<&str>,
    channels: Vec<(usize, &Part<'a>, zams_solve::ChannelDrive)>,
    g_min: f64,
    volts: impl Fn(&str) -> f64,
    flow: impl Fn(&str) -> Option<f64>,
    missing: &mut Vec<(usize, &'a str)>,
) -> Vec<(&'a str, &'a str)> {
    // Freeze the passive components before adding any channel edges.
    // A common supply does not short independently biased gates together.
    let mut roots = BTreeMap::new();
    for &pin in graph.keys() {
        if !rails.contains(pin) && !roots.contains_key(pin) {
            for node in reach_avoiding(graph, [pin], rails) {
                roots.insert(node, pin);
            }
        }
    }
    let net = |pin: &'a str| roots.get(pin).copied().unwrap_or(pin);
    let mut pending = Vec::new();
    let mut edges = Vec::new();
    for (i, p, drive) in channels {
        let (a, b) = (p.pins[0], p.pins[2]);
        let (drain, source) = if drive.reversed { (b, a) } else { (a, b) };
        // A control tied to the drain adds its partial there. A control
        // following the source keeps its source-relative voltage fixed.
        let mut gd = drive.drain_conductance;
        let mut gs = drive.drain_conductance;
        for (i, gm) in [(1, drive.gm), (3, drive.gmbs)] {
            if let Some(&pin) = p.pins.get(i) {
                if net(pin) == net(drain) {
                    gd += gm;
                }
                if net(pin) != net(source) {
                    gs += gm;
                }
            }
        }
        let limit = g_min * (volts(drain) - volts(source)).abs().max(0.026);
        for (from, to, slope, current) in [
            (source, drain, gd, drive.current),
            (drain, source, gs, -drive.current),
        ] {
            if slope >= g_min {
                edges.push((from, to));
                graph.entry(from).or_default().push(to);
            } else if current.abs() > limit && !rails.contains(to) {
                pending.push((i, from, to, current.signum(), limit));
            }
        }
    }

    // Sum -dQ/dt over the reachable load, including wiring and pass gates.
    // Balanced DC current supplies no slew. Apply each round together so a
    // stack of saturated devices resolves independently of netlist order.
    while !pending.is_empty() {
        let mut added = Vec::new();
        pending.retain(|&(p, from, to, sign, limit)| {
            let total: Option<f64> = reach_avoiding(graph, [to], rails)
                .into_iter()
                .map(&flow)
                .sum();
            match total {
                Some(i) if sign * i > limit => added.push((from, to)),
                Some(_) => return true,
                None => missing.push((p, to)),
            }
            false
        });
        if added.is_empty() {
            break;
        }
        for (from, to) in added {
            edges.push((from, to));
            graph.entry(from).or_default().push(to);
        }
    }
    edges
}

fn bulk_checks(parts: &[Part], t: f64, read: impl Fn(&str) -> Option<f64>, out: &mut Report) {
    for p in parts.iter().filter(|p| p.kind == 'm' && p.pins.len() >= 4) {
        let Some(model) = &p.mos else {
            out.missing(BULK, p, "junction polarity");
            continue;
        };
        let sign = if model.kind == MosType::Pmos { -1. } else { 1. };
        for pin in [0, 2] {
            if let (Some(b), Some(d)) = (read(p.pins[3]), read(p.pins[pin])) {
                if voltage_exceeds(sign * b, sign * d, 0.3) {
                    let bias = sign * (b - d);
                    out.fail(
                        BULK,
                        p.name,
                        p.loc,
                        t,
                        (bias, [f64::NEG_INFINITY, 0.3], "V"),
                    );
                }
            }
        }
    }
}

// A dependent behavioral current can supply a DC path, but its
// incremental conductance is unknown to the connectivity checks.
fn uncertain_current(p: &Part) -> bool {
    p.kind == 'b' && p.law.is_some_and(|e| !e.independent(true))
}

// At DC a series line imposes V(a,b) - V(c,d) = I R. Cancel common
// terminals before adding the branch (R = 0 for an ideal line).
fn through<'a>(p: &Part<'a>) -> Option<(&'a str, &'a str)> {
    if p.kind == 'o' && p.value.is_none() {
        return None;
    }
    match *p.pins.as_slice() {
        [a, b, c, d] if b == d => Some((a, c)),
        [a, b, c, d] if a == c => Some((b, d)),
        [a, b, c, d] if a == b => Some((c, d)),
        [a, b, c, d] if c == d => Some((a, b)),
        _ => None,
    }
}

// With separate returns the differential constraint determines the
// fourth potential once the other three have paths to a reference.
// Propagate through cascades without shorting the two return networks.
fn driven<'a>(graph: &Graph<'a>, unresolved: &[&Part<'a>]) -> BTreeSet<&'a str> {
    let mut nodes = reach(graph, ["0"]);
    loop {
        let before = nodes.len();
        for line in unresolved.iter().filter(|p| p.kind == 't') {
            let mut open = line.pins.iter().copied().filter(|n| !nodes.contains(n));
            if let Some(pin) = open.next() {
                if open.all(|n| n == pin) {
                    nodes.extend(reach(graph, [pin]));
                }
            }
        }
        if nodes.len() == before {
            return nodes;
        }
    }
}

// A zero-volt meter preserves the high level in either direction. Check
// the bound source card, since a waveform can also have zero initial bias.
// A unity buffer copies a level only from its control to its output.
fn source_links<'a>(
    deck: &'a deck::LoadedDeck,
    parts: &[Part<'a>],
    links: &mut Vec<(&'a str, &'a str)>,
    unknown: &mut BTreeSet<&'a str>,
    meters: &mut Graph<'a>,
) {
    let mut resolved = BTreeSet::new();
    for e in deck.elements() {
        match (e.kind, e.nodes.as_slice()) {
            ('v', [a, b]) if a != "0" && b != "0" => {
                let dc = match e.args.as_slice() {
                    [v] => crate::expr::scalar(v).ok(),
                    [keyword, v] if keyword == "dc" => crate::expr::scalar(v).ok(),
                    _ => None,
                };
                if dc == Some(0.) {
                    link(meters, a, b);
                    links.extend([(a.as_str(), b.as_str()), (b.as_str(), a.as_str())]);
                    resolved.insert(e.name.as_str());
                }
            }
            ('e', [out, n, input, reference])
                if n == reference
                    && matches!(e.args.as_slice(), [v] if crate::expr::scalar(v).ok() == Some(1.)) =>
            {
                links.push((input, out));
                resolved.insert(e.name.as_str());
            }
            _ => (),
        }
    }
    for (device, _) in &deck.extra {
        if let Extra::Linear {
            name,
            p,
            n,
            voltage: true,
            gain,
            control:
                Control::Voltage {
                    p: input,
                    n: reference,
                    td: None,
                },
        } = device
        {
            if n == reference && *gain == 1. {
                links.push((input, p));
                resolved.insert(name);
            }
        }
    }
    // Inventory includes behavioral, delayed, Laplace and current-controlled
    // voltage sources. Only the first two terminals are outputs. The caller
    // removes fixed references (including ground) before propagating.
    for p in parts {
        if matches!(p.kind, 'v' | 'e' | 'h') && !resolved.contains(p.name) {
            unknown.extend(p.pins.iter().take(2).copied());
        }
    }
}

fn static_checks<'a>(
    parts: &[Part<'a>],
    deck: &'a deck::LoadedDeck,
    c: &Circuit,
    rails: &BTreeMap<&str, f64>,
    highs: BTreeMap<&'a str, f64>,
    out: &mut Report,
) {
    let mut graph = Graph::new();
    let mut drivers = Vec::new();
    let mut unknown = BTreeSet::new();
    let mut meters = Graph::new();
    source_links(deck, parts, &mut drivers, &mut unknown, &mut meters);
    unknown.retain(|node| !rails.contains_key(node));
    let mut unresolved = Vec::new();
    for p in parts {
        if p.osdi().is_some() {
            out.missing(LEVEL, p, "PMOS threshold");
            if p.kind != 'm' {
                out.missing(GATE, p, "gate identity");
                out.missing(BULK, p, "junction polarity");
                // An opaque terminal may supply a DC path to this net.
                unresolved.push(p);
            }
        }
        if p.pins.len() < 2 {
            continue;
        }
        match p.kind {
            't' | 'o' => {
                if let Some((a, b)) = through(p) {
                    link(&mut graph, a, b);
                    drivers.extend([(a, b), (b, a)]);
                } else {
                    unresolved.push(p);
                }
            }
            'b' if uncertain_current(p) => unresolved.push(p),
            'v' | 'r' | 'l' | 'd' | 's' | 'w' | 'e' | 'h' => link(&mut graph, p.pins[0], p.pins[1]),
            'g' if p.value.is_some_and(|g| g > 0.) => link(&mut graph, p.pins[0], p.pins[1]),
            'j' if p.pins.len() == 3 => link(&mut graph, p.pins[0], p.pins[2]),
            'm' if p.pins.len() >= 4 => {
                link(&mut graph, p.pins[0], p.pins[2]);
                if p.mos.as_ref().is_some_and(|m| m.kind == MosType::Pmos) {
                    // Either diffusion can be the supply side of a pass gate.
                    let (d, s) = (p.pins[0], p.pins[2]);
                    drivers.extend([(s, d), (d, s)]);
                }
            }
            'q' => {
                for &pin in &p.pins[1..] {
                    link(&mut graph, p.pins[0], pin);
                }
            }
            _ => (),
        }
        if matches!(p.kind, 'r' | 'l' | 's' | 'w') {
            drivers.extend([(p.pins[0], p.pins[1]), (p.pins[1], p.pins[0])]);
        }
    }
    let grounded = driven(&graph, &unresolved);
    // Keep the device identity even when a passive net separates it from the gate.
    let mut uncertain = BTreeMap::new();
    for p in unresolved {
        for &pin in &p.pins {
            if !grounded.contains(pin) && !uncertain.contains_key(pin) {
                for node in reach(&graph, [pin]) {
                    uncertain.insert(node, p);
                }
            }
        }
    }
    let floating = c.unreferenced_nodes();
    // Walk upstream from each pin. Fixed rails end a path, and the visited
    // set bounds the walk even for cyclic pass networks.
    assert!(highs.values().all(|v| v.is_finite()));
    let mut upstream = Graph::new();
    for (from, to) in drivers {
        if !rails.contains_key(to) {
            upstream.entry(to).or_default().push(from);
        }
    }
    // A nonpositive DC rail can supply a receiver, but a pull-down to it
    // is not a logic high. Waveforms can have a real zero or negative high.
    let mut returns = BTreeSet::from(["0"]);
    for p in parts.iter().filter(|p| p.kind == 'v') {
        if let [pin, "0"] | ["0", pin] = *p.pins.as_slice() {
            if highs.get(pin).is_some_and(|&v| v <= 0.) && c.source_is_dc(p.name) {
                returns.insert(pin);
            }
        }
    }
    for p in parts.iter().filter(|p| p.kind == 'm' && p.pins.len() >= 4) {
        let gate = p.pins[1];
        if !grounded.contains(gate) || floating.contains(&gate) {
            if let Some(source) = uncertain.get(gate) {
                let path = match source.kind {
                    'b' => "a known DC path through a behavioral law",
                    'n' => "a known DC path through the OSDI model",
                    _ => "a known DC path through the line",
                };
                out.missing(GATE, source, path);
            } else {
                out.fail(GATE, p.name, p.loc, 0., (0., [1., f64::INFINITY], "path"));
            }
        }
        let Some(model) = &p.mos else { continue };
        if model.kind != MosType::Pmos || gate == "0" || !out.rules.contains_key(&LEVEL) {
            continue;
        }
        // Either diffusion can supply a pass gate. Trace each side without
        // crossing the receiver itself, so a lower, independent rail on
        // the other side can still drive the gate.
        let (d, s) = (p.pins[0], p.pins[2]);
        let mut supplies = BTreeSet::new();
        let mut tracking = BTreeSet::new();
        let mut receiver = None;
        for (end, other) in [(d, s), (s, d)] {
            let mut blocked = BTreeSet::from([other]);
            blocked.remove(end);
            let side = reach_avoiding(&upstream, [end], &blocked);
            let high = side
                .iter()
                .filter_map(|n| highs.get(n).copied())
                .reduce(f64::max);
            supplies.extend(side);
            if high > receiver {
                tracking.clear();
                receiver = high;
            }
            if high == receiver {
                tracking.extend(reach(&meters, [end]));
            }
        }
        // A high derived from the receiver's own selected supply tracks
        // that supply. Cut every path through it, including meter aliases.
        let (inputs, tracks) = reach_until(&upstream, [gate], &tracking);
        let driver = inputs
            .difference(&returns)
            .filter_map(|n| highs.get(n).copied())
            .reduce(f64::min);
        let Some(driver) = driver else {
            // Distinguish a tracking or tied-low gate from an undriven one.
            if !inputs.is_disjoint(&unknown) || (!tracks && inputs.is_disjoint(&returns)) {
                out.missing(LEVEL, p, "resolved supply domain");
            }
            continue;
        };
        let Some(receiver) = receiver else {
            out.missing(LEVEL, p, "resolved supply domain");
            continue;
        };
        // An unknown leg can only increase the worst known drop.
        if receiver > driver {
            let Some(threshold) = model.threshold else {
                out.missing(LEVEL, p, "PMOS threshold");
                continue;
            };
            if voltage_exceeds(receiver, driver, threshold) {
                let drop = receiver - driver;
                out.fail(
                    LEVEL,
                    p.name,
                    p.loc,
                    0.,
                    (drop, [f64::NEG_INFINITY, threshold], "V"),
                );
                continue;
            }
        }
        if !inputs.is_disjoint(&unknown) || !supplies.is_disjoint(&unknown) {
            out.missing(LEVEL, p, "resolved supply domain");
        }
    }
    bulk_checks(parts, 0., |s| rails.get(s).copied(), out);
}

#[derive(Clone, Copy, PartialEq)]
struct SlewReference {
    base: f64,
    swing: f64,
}

struct SlewBand {
    name: String,
    node: zams_solve::Node,
    reference: SlewReference,
    transition: Option<Transition>,
}

struct Transition {
    rising: bool,
    start: f64,
    inferred: Option<Excursion>,
}

struct Excursion {
    initial: f64,
    extreme: f64,
    extreme_time: f64,
    last_advance: (f64, f64),
}

impl Transition {
    // Without a threshold crossing, require a net excursion large enough
    // to distinguish an incomplete edge from small bias ripple.
    fn significant(&self, swing: f64) -> bool {
        self.inferred
            .as_ref()
            .is_none_or(|e| (e.extreme - e.initial).abs() >= 0.01 * swing)
    }

    // Only inferred edges can reverse in the band. Accumulate the retreat
    // from the running extremum. On reversal, return the preceding interval
    // without counting a noisy plateau against either edge.
    fn advance(
        &mut self,
        (start, left): (f64, f64),
        (time, value): (f64, f64),
        swing: f64,
        deadband: f64,
    ) -> Option<(f64, f64)> {
        let e = self.inferred.as_mut()?;
        // A return to a noisy peak or trough can also delay departure.
        if (left - e.initial).abs() <= deadband {
            self.start = start;
            e.last_advance.0 = start;
        }
        // Keep the extremum at the initial voltage until departure. Two
        // samples inside the deadband can be more than one deadband apart.
        if e.extreme == e.initial {
            if (value - e.initial).abs() <= deadband {
                return None;
            }
            self.rising = value > e.initial;
        }
        if (left - e.extreme).abs() <= deadband {
            // Date the next edge from the last sample on a noisy plateau.
            e.extreme_time = start;
        }
        let retreat = if self.rising {
            e.extreme - value
        } else {
            value - e.extreme
        };
        if retreat <= 0. {
            e.extreme = value;
            e.extreme_time = time;
            // A new high or low within the noise need not extend this edge.
            // Compare against the last advance so slow motion still adds up.
            if (value - e.last_advance.1).abs() > deadband {
                e.last_advance = (time, value);
            }
        } else if retreat > deadband {
            let end = e.last_advance.0;
            let next = Self {
                rising: !self.rising,
                start: e.extreme_time,
                inferred: Some(Excursion {
                    initial: e.extreme,
                    extreme: value,
                    extreme_time: time,
                    last_advance: (time, value),
                }),
            };
            let previous = std::mem::replace(self, next);
            return previous.significant(swing).then_some((previous.start, end));
        }
        None
    }
}

// A path's ordered terminal pair distinguishes opposite currents even when
// both endpoints of a step exceed i-min. High-Z intervals have no direction.
type IntervalKey = (usize, String, Option<(usize, usize)>);

struct Active<'a> {
    keys: BTreeSet<IntervalKey>,
    network: Option<gth::Network<'a>>,
}

struct Interval {
    start: f64,
    witness: Option<gth::Witness>,
}

#[derive(Default)]
struct Monitor {
    switches: Vec<bool>,
    since: BTreeMap<IntervalKey, Interval>,
    bands: Vec<SlewBand>,
    series: BTreeMap<String, zams_solve::Node>,
    distributed: BTreeSet<zams_solve::Node>,
}
// Sum after tying local terminals that connect to the same external node.
fn add_caps(values: &mut [f64], caps: &TerminalCaps) {
    for (i, &pin) in caps.nodes.iter().enumerate() {
        if pin == zams_solve::GROUND {
            continue;
        }
        for (j, &other) in caps.nodes.iter().enumerate() {
            if pin == other {
                values[pin.0] += caps.c[i * caps.nodes.len() + j];
            }
        }
    }
}

fn node_caps(parts: &[Part], c: &Circuit, x: &[f64], t: f64) -> Result<Vec<f64>> {
    // Refer each device to its public pins before summing. A diagonal
    // of the global Jacobian would miss charge behind series resistance.
    // For BJTs and MOS1 with access resistors, use intrinsic charge
    // plates. Reducing the channel admittance would also fold in gm.
    let intrinsic = c.has_transistor_access_resistors();
    let mut values = if intrinsic {
        c.transistor_load_capacitances(x)?
    } else {
        vec![0.; x.len()]
    };
    for (name, caps) in c.charge_caps(x, t) {
        let caps = caps.map_err(|e| format!("{name}: {e}"))?;
        add_caps(&mut values, &caps);
    }
    for &(p, n, cap) in c.fixed_capacitors() {
        if p != n {
            for pin in [p, n] {
                if pin != zams_solve::GROUND {
                    values[pin.0] += cap;
                }
            }
        }
    }
    let mut mos = c.mos1_points(x);
    for p in parts {
        let caps = match p.stamp {
            Stamp::Osdi(i) => {
                if t > 0. && c.osdi_model_info(i).is_some_and(|info| info.uses_abstime) {
                    return Err(
                        format!("{} lacks time-dependent terminal capacitances", p.name).into(),
                    );
                }
                c.osdi_caps(i, x)
            }
            Stamp::Primitive(_) if intrinsic && matches!(p.kind, 'm' | 'q') => continue,
            Stamp::Primitive(_) if p.kind == 'm' => {
                mos.next().ok_or("missing MOS1 stamp")?.map(|p| p.caps)
            }
            Stamp::Primitive(i) if p.kind == 'q' => c.bjt_point(i, x).map(|p| p.caps),
            Stamp::Primitive(i) if p.kind == 'd' => c.diode_caps(i, x),
            Stamp::Jfet(i, _) | Stamp::Primitive(i) if p.kind == 'j' => c.jfet_caps(i, x),
            _ => continue,
        };
        let caps = caps.map_err(|e| format!("{}: {e}", p.name))?;
        add_caps(&mut values, &caps);
    }
    Ok(values)
}

fn origin<'a>(parts: &[Part<'a>], node: &str) -> Option<&'a SourceLine> {
    parts
        .iter()
        .find(|p| p.pins.contains(&node))
        .and_then(|p| p.loc)
}

fn extend_slew_domains<'a>(
    parts: &[Part<'a>],
    rails: &BTreeSet<&str>,
    drives: &mut BTreeMap<&'a str, SlewReference>,
) {
    // Trace passive paths and channel terminals, never controls.
    // Stop at each ideal drive so a shared rail cannot join loads.
    let mut graph = Graph::new();
    for p in parts {
        let pins = match (p.kind, p.pins.as_slice()) {
            ('r' | 'l' | 's' | 'w' | 'd', &[a, b, ..]) => Some((a, b)),
            ('m' | 'j', &[d, _, s, ..]) => Some((d, s)),
            ('t' | 'o', _) => through(p),
            _ => None,
        };
        if let Some((a, b)) = pins {
            link(&mut graph, a, b);
        }
    }
    let mut visited = BTreeSet::new();
    for &pin in graph.keys() {
        if rails.contains(pin) || visited.contains(pin) {
            continue;
        }
        let component = reach_avoiding(&graph, [pin], rails);
        visited.extend(component.iter().copied());
        let mut refs = component
            .iter()
            .flat_map(|n| &graph[n])
            .filter_map(|n| drives.get(n));
        let reference = refs
            .next()
            .filter(|first| refs.all(|r| r == *first))
            .copied();

        if let Some(reference) = reference {
            drives.extend(component.into_iter().map(|n| (n, reference)));
        }
    }
}

impl Limits {
    fn slew_reference(&mut self, parts: &[Part], c: &Circuit, out: &mut Report) -> Vec<SlewBand> {
        // V(a) - V(b) is the source waveform. Walk only the component tied
        // to ground, reversing both the sign and the extrema when needed.
        let mut links = BTreeMap::new();
        // The inventory also classifies behavioral voltage outputs as 'v'.
        for p in parts
            .iter()
            .filter(|p| p.kind == 'v' && c.source_bias(p.name, 0., false).is_some())
        {
            let &[a, b] = p.pins.as_slice() else { continue };
            links.entry(b).or_insert_with(Vec::new).push((a, p, false));
            links.entry(a).or_insert_with(Vec::new).push((b, p, true));
        }
        let mut seen = BTreeSet::from(["0"]);
        let mut stack = vec![("0", 0., 0.)];
        let mut levels = Vec::new();
        let mut positive = 0_f64;
        while let Some((node, min, max)) = stack.pop() {
            for &(other, p, reverse) in links.get(node).into_iter().flatten() {
                if !seen.insert(other) {
                    continue;
                }
                // Two varying sources need not attain their extrema together.
                let Some((lo, hi)) = c
                    .source_levels(p.name)
                    .filter(|(lo, hi)| min == max || lo == hi)
                else {
                    if self.vdd == 0. {
                        out.missing(SLEW, p, "a finite ground-referenced swing");
                        return Vec::new();
                    }
                    continue;
                };
                let (low, high) = if reverse {
                    (min - hi, max - lo)
                } else {
                    (min + lo, max + hi)
                };
                stack.push((other, low, high));
                if low >= 0. {
                    positive = positive.max(high);
                }
                levels.push((other, low, high));
            }
        }

        // A bipolar source defines its own low and swing. It contributes
        // neither to the high of positive logic nor to another source's low.
        let mut drives = BTreeMap::new();
        for (name, low, high) in levels {
            let (base, width) = if low >= 0. {
                (0., positive)
            } else {
                (low, if low == high { -low } else { high - low })
            };
            let swing = if self.vdd > 0. { self.vdd } else { width };
            if swing > 0. {
                drives.insert(name, SlewReference { base, swing });
            }
        }
        if self.vdd == 0. {
            self.vdd = drives.values().map(|r| r.swing).fold(0., f64::max);
        }
        if self.vdd <= 0. || !self.vdd.is_finite() {
            out.unknown(SLEW, "No positive swing reference. Supply --vdd.");
            return Vec::new();
        }
        let positive_only = drives.values().all(|r| r.base == 0.);
        if !positive_only {
            extend_slew_domains(parts, &seen, &mut drives);
        }
        let mut bands = Vec::new();
        for (name, node) in c.named_nodes().filter(|(name, _)| self.selected(name)) {
            let reference = if positive_only {
                Some(SlewReference {
                    base: 0.,
                    swing: self.vdd,
                })
            } else {
                drives.get(name).copied()
            };
            let Some(reference) = reference else {
                out.unknown(SLEW, &format!("Ambiguous slew reference on {name}"));
                continue;
            };
            bands.push(SlewBand {
                name: name.to_owned(),
                node,
                reference,
                transition: None,
            });
        }
        if let [band] = &bands[..] {
            self.vdd = band.reference.swing;
        }
        bands
    }

    fn selected(&self, node: &str) -> bool {
        self.node.as_ref().is_none_or(|n| n == node)
    }
}

impl Monitor {
    fn new(
        parts: &[Part],
        c: &Circuit,
        l: &Limits,
        out: &mut Report,
        bands: Vec<SlewBand>,
    ) -> Self {
        // Stiff branches solve directly for current. In particular a
        // jumper's zero voltage drop cannot recover its current via V/R.
        let series = parts
            .iter()
            .filter(|p| p.kind == 'r')
            .filter_map(|p| {
                let &[a, b] = p.pins.as_slice() else {
                    return None;
                };
                let row = c.spice_resistor_probe(c.node(a)?, c.node(b)?, p.value?).1?;
                Some((p.name.to_owned(), row))
            })
            .collect();
        // A distributed line has no lumped terminal charge stamp. The
        // known capacitance on each selected pin is only a lower bound.
        let mut distributed = BTreeSet::new();
        for p in parts.iter().filter(|p| matches!(p.kind, 't' | 'o')) {
            // A near-end branch sample alone cannot establish the
            // direction or magnitude of the far-end current.
            out.missing(PATH, p, "both port currents");
            out.missing(FLOAT_PATH, p, "both port currents");
            if out.rules.contains_key(&CAP) {
                for &pin in &p.pins {
                    if let Some(node) = c
                        .node(pin)
                        .filter(|&n| n != zams_solve::GROUND && l.selected(pin))
                    {
                        out.missing(CAP, p, "a lumped equivalent for distributed capacitance");
                        distributed.insert(node);
                    }
                }
            }
        }
        Self {
            bands,
            series,
            distributed,
            ..Self::default()
        }
    }

    fn observe(
        &mut self,
        parts: &[Part],
        sim: &zams_solve::Simulator,
        step: Option<&DenseStep>,
        l: &Limits,
        out: &mut Report,
    ) -> Result<()> {
        let (c, x, t) = (&sim.circuit, sim.x.as_ref(), sim.time);
        if out.rules.contains_key(&BULK) {
            bulk_checks(parts, t, |s| c.node(s).map(|id| voltage(x, id)), out);
        }
        if out.rules.contains_key(&CAP) {
            match node_caps(parts, c, x, t) {
                Ok(caps) => {
                    for (name, node) in c.named_nodes().filter(|(s, _)| l.selected(s)) {
                        let value = caps[node.0];
                        if !value.is_finite() {
                            out.unknown(CAP, &format!("No finite capacitance on {name}"))
                        } else if value > l.cap[1]
                            || (value < l.cap[0] && !self.distributed.contains(&node))
                        {
                            out.fail(CAP, name, origin(parts, name), t, (value, l.cap, "F"));
                        }
                    }
                }
                Err(e) => out.unknown(CAP, &e.to_string()),
            }
        }
        if !out.rules.keys().any(|i| (HIGHZ..=FLOAT_PATH).contains(i)) {
            return Ok(());
        }
        let active = Self::active(parts, c, x, t, l, out, &self.series);
        // The solver lands discrete crossings on step boundaries. The
        // endpoint already sees the new contacts, while the dense interior
        // retains the incoming state. Sample the stage to include events
        // that landed at the left boundary (e.g. a PWL corner).
        let incoming = std::mem::replace(&mut self.switches, c.switch_state_snapshot());
        let interior = step
            .filter(|_| incoming != self.switches)
            .map(|step| c.with_switch_bias(&incoming, &step.stage))
            .transpose()?;
        let c = interior.as_ref().unwrap_or(c);
        // A hit can start or end between accepted samples. Bracket changes on
        // the dense step instead of rounding the duration to two mesh points.
        let crossing = |key: &IntervalKey, entering: bool, out: &mut Report| {
            let Some(step) = step else { return t };
            let mut bias = vec![0.; x.len()];
            let mut lo = 0.;
            let mut hi = 1.;
            for _ in 0..44 {
                let mid = 0.5 * (lo + hi);
                for (i, v) in bias.iter_mut().enumerate() {
                    *v = step.node_at(zams_solve::Node(i), mid);
                }
                let state = Self::active(parts, c, &bias, step.time_at(mid), l, out, &self.series);
                if state.keys.contains(key) == entering {
                    hi = mid
                } else {
                    lo = mid
                }
            }
            step.time_at(hi)
        };
        let duration = |key: &IntervalKey, interval: &Interval, end: f64, out: &mut Report| {
            let start = interval.start;
            let dwell = end - start;
            if dwell >= l.t {
                if let Some(w) = &interval.witness {
                    out.violation(
                        HIGHZ,
                        &key.1,
                        origin(parts, &key.1),
                        start,
                        (w.value, [l.g, f64::INFINITY], "S"),
                        Some((w, dwell)),
                    );
                } else {
                    let loc = parts.iter().find(|p| p.name == key.1).and_then(|p| p.loc);
                    out.fail(key.0, &key.1, loc, start, (dwell, [0., l.t], "s"));
                }
            }
        };
        self.since.retain(|key, interval| {
            if active.keys.contains(key) {
                return true;
            }
            duration(key, interval, crossing(key, false, out), out);
            false
        });
        for key in active.keys {
            let interval = self.since.entry(key.clone()).or_insert_with(|| Interval {
                start: crossing(&key, true, out),
                // Keep the first accepted failing bias even if the duration
                // becomes binding on a step that leaves the high-Z interval.
                witness: active
                    .network
                    .as_ref()
                    .filter(|_| key.0 == HIGHZ)
                    .map(|net| net.witness(&key.1, parts)),
            });
            duration(&key, interval, t, out);
        }
        Ok(())
    }

    fn active<'a>(
        parts: &[Part<'a>],
        c: &'a Circuit,
        x: &[f64],
        t: f64,
        l: &Limits,
        out: &mut Report,
        series: &BTreeMap<String, zams_solve::Node>,
    ) -> Active<'a> {
        let samples = inventory::sample(parts, c, x, t, true);
        let network =
            (out.rules.contains_key(&HIGHZ) || out.rules.contains_key(&FLOAT_PATH)).then(|| {
                let mut net = gth::Network::new(c, parts, &samples, x, l.g);
                net.add_drives(c, parts, &samples, x, t);
                net
            });
        let mut keys = BTreeSet::new();
        if let Some(net) = network.as_ref().filter(|_| out.rules.contains_key(&HIGHZ)) {
            for (name, _) in c.named_nodes().filter(|(name, _)| l.selected(name)) {
                match net.verdict(name) {
                    gth::Verdict::Pass => (),
                    gth::Verdict::Fail => {
                        keys.insert((HIGHZ, name.to_owned(), None));
                    }
                    gth::Verdict::Unknown(Some(i)) => {
                        out.missing(HIGHZ, &parts[i], "terminal conductance")
                    }
                    gth::Verdict::Unknown(None) => out.unknown(
                        HIGHZ,
                        &format!("Cannot resolve G_th for {name} within the mesh limit"),
                    ),
                }
            }
        }
        if !out.rules.contains_key(&PATH) && !out.rules.contains_key(&FLOAT_PATH) {
            return Active { keys, network };
        }
        let mut rails = BTreeSet::from(["0"]);
        let mut forward = Graph::new();
        let mut reverse = Graph::new();
        let mut paths = vec![];
        for (p, mut s) in parts.iter().zip(samples) {
            if p.pins.len() < 2 || matches!(p.kind, 't' | 'o' | 'c') {
                continue;
            }
            if p.kind == 'n' && p.osdi().is_some() && p.pins.len() > 2 {
                for i in PATH..=FLOAT_PATH {
                    out.missing(i, p, "terminal identity");
                }
                continue;
            }
            if let Some(&row) = series.get(p.name) {
                let i = voltage(x, row);
                s.currents.clear();
                s.currents.extend([i, -i]);
            }
            if matches!(p.kind, 'v' | 'e' | 'h') {
                let (a, b) = (p.pins[0], p.pins[1]);
                if a == "0" || b == "0" {
                    // Ground-referenced drives are path endpoints. A series
                    // source, including a zero-volt sensor, is a path edge.
                    rails.extend([a, b]);
                    continue;
                }
            } else if s.missing_native_gds
                || matches!(p.stamp, Stamp::Bsim4(_)) && s.conductance.is_none()
            {
                for i in PATH..=FLOAT_PATH {
                    out.missing(i, p, "terminal conductance");
                }
                continue;
            }

            // Positive terminal currents enter the element. Match each to
            // outgoing terminals, including base and body paths. Control
            // pins on a two-terminal source carry no output current.
            let count = if matches!(p.kind, 'm' | 'q' | 'j') {
                p.pins.len()
            } else {
                2
            };
            // Apply the path threshold to net current at each external node.
            // A diode-connected BJT's collector and base share one lead.
            if count > 2 {
                for j in 1..count.min(s.currents.len()) {
                    if let Some(i) = p.pins[..j].iter().position(|pin| *pin == p.pins[j]) {
                        s.currents[i] += s.currents[j];
                        s.currents[j] = 0.;
                    }
                }
            }
            let Some(currents) = s
                .currents
                .get(..count)
                .filter(|v| v.iter().all(|i| i.is_finite()))
            else {
                out.missing(PATH, p, "terminal current");
                out.missing(FLOAT_PATH, p, "terminal current");
                continue;
            };
            for (i, (&from, &input)) in p.pins.iter().zip(currents).enumerate() {
                if input <= l.i {
                    continue;
                }
                for (j, (&to, &output)) in p.pins.iter().zip(currents).enumerate() {
                    if output < -l.i && from != to {
                        forward.entry(from).or_default().push(to);
                        reverse.entry(to).or_default().push(from);
                        paths.push((from, to, p, (i, j)));
                    }
                }
            }
        }
        // Require both a supplying and a sinking rail. A charging load alone
        // does not form a static path between two supplies.
        let volts = |s: &str| c.node(s).map_or(0., |n| voltage(x, n));
        // A series supply delivering power can also feed a local load
        // returning to its lower terminal. Its own current runs uphill, so
        // a separate path back is still required. A meter adds no rails.
        for &(from, to, p, _) in &paths {
            if matches!(p.kind, 'v' | 'e' | 'h') && volts(from) < volts(to) {
                rails.extend([from, to]);
            }
        }
        let gate_drive = network
            .as_ref()
            .filter(|_| out.rules.contains_key(&FLOAT_PATH));
        for &source in &rails {
            let downstream = reach(&forward, [source]);
            let upstream = reach(
                &reverse,
                rails.iter().copied().filter(|s| volts(s) < volts(source)),
            );
            for &(a, b, p, direction) in &paths {
                if downstream.contains(a) && upstream.contains(b) {
                    if out.rules.contains_key(&PATH) {
                        keys.insert((PATH, p.name.to_owned(), Some(direction)));
                    }
                    if let Some(net) = gate_drive.filter(|_| p.kind == 'm') {
                        match net.verdict(p.pins[1]) {
                            gth::Verdict::Pass => (),
                            gth::Verdict::Fail => {
                                keys.insert((FLOAT_PATH, p.name.to_owned(), Some(direction)));
                            }
                            gth::Verdict::Unknown(_) => {
                                out.missing(FLOAT_PATH, p, "known gate conductance")
                            }
                        }
                    }
                }
            }
        }
        Active { keys, network }
    }

    fn finish_slew(
        &self,
        sim: &zams_solve::Simulator,
        parts: &[Part],
        l: &Limits,
        out: &mut Report,
    ) {
        for band in &self.bands {
            if let Some(edge) = band
                .transition
                .as_ref()
                .filter(|e| e.significant(band.reference.swing))
            {
                out.slew_interval(parts, &band.name, edge.start, sim.time, l.slew, false);
            }
        }
    }

    fn slew(
        &mut self,
        step: &DenseStep,
        before: &[f64],
        parts: &[Part],
        sim: &zams_solve::Simulator,
        l: &Limits,
        out: &mut Report,
    ) {
        let deadband = sim.circuit.newton_tolerances()[2];
        for band in &mut self.bands {
            let (name, node) = (band.name.as_str(), band.node);
            let SlewReference { base, swing } = band.reference;
            let (low, high) = (base + 0.1 * swing, base + 0.9 * swing);
            // Split the dense quadratic at its vertex so each bracket is monotone.
            let at = |u| step.node_at(node, u);
            let (y0, ym, y1) = (at(0.), at(0.5), at(1.));
            let a = 2. * (y1 + y0 - 2. * ym);
            let vertex = (a + y0 - y1) / (2. * a);
            let (turn, peak) = if vertex > 0. && vertex < 1. {
                (vertex, at(vertex))
            } else {
                (1., y1)
            };
            // Projection may change the voltage at either boundary. Feed
            // those jumps through the same edge tracker at zero elapsed time.
            for (u, left, v, right) in [
                (0., voltage(before, node), 0., y0),
                (0., y0, turn, peak),
                (turn, peak, 1., y1),
                (1., y1, 1., voltage(&sim.x, node)),
            ] {
                if left == right {
                    continue;
                }
                let rising = right > left;
                let (entry, exit) = if rising { (low, high) } else { (high, low) };
                // A touch or plateau can reverse exactly at the entry
                // threshold. The return leaves the band at the left endpoint.
                if left == exit {
                    if let Some(edge) = band.transition.take() {
                        out.slew_interval(parts, name, edge.start, step.time_at(u), l.slew, false);
                    }
                    continue;
                }
                // Start on any motion, even when each step is below vntol.
                // Keep a witnessed entry until the signal leaves the band.
                if left == entry || (low < left && left < high) {
                    let start = step.time_at(u);
                    let edge = band.transition.get_or_insert(Transition {
                        rising,
                        start,
                        inferred: (left != entry).then_some(Excursion {
                            initial: left,
                            extreme: left,
                            extreme_time: start,
                            last_advance: (start, left),
                        }),
                    });
                    if let Some((begin, end)) =
                        edge.advance((start, left), (step.time_at(v), right), swing, deadband)
                    {
                        out.slew_interval(parts, name, begin, end, l.slew, false);
                    }
                }
                for (start, target) in [(true, entry), (false, exit)] {
                    if !(if rising {
                        left < target && target <= right
                    } else {
                        left > target && target >= right
                    }) {
                        continue;
                    }
                    let (mut lo, mut hi) = (u, v);
                    for _ in 0..52 {
                        let mid = (lo + hi) * 0.5;
                        if mid == lo || mid == hi {
                            break;
                        }
                        if (at(mid) < target) == rising {
                            lo = mid
                        } else {
                            hi = mid
                        }
                    }
                    let t = step.time_at(hi);
                    if start {
                        band.transition = Some(Transition {
                            rising,
                            start: t,
                            inferred: None,
                        });
                    } else if let Some(edge) = band.transition.take() {
                        // Returning through the entry threshold ends an
                        // incomplete edge. Its elapsed time still bounds slew.
                        out.slew_interval(
                            parts,
                            name,
                            edge.start,
                            t,
                            l.slew,
                            edge.rising == rising && edge.inferred.is_none(),
                        );
                    }
                }
            }
        }
    }
}
