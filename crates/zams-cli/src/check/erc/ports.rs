//! Static port checks on the unflattened SPICE hierarchy. A child's private
//! names never become extraction evidence in its parent.
use super::{link, reach, Check, Exit, Graph, Located, Report, DEFAULT_RULES};
use crate::{cards, devices, expr, front, outcome, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

pub(super) const RULES: [&str; 2] = ["disconnected_port", "isolated_rail"];
const DISCONNECTED: usize = DEFAULT_RULES.len();
const ISOLATED: usize = DISCONNECTED + 1;

fn matches(pattern: &str, name: &str) -> bool {
    let (mut pattern, mut name) = (pattern.as_bytes(), name.as_bytes());
    let mut star = None;
    while let Some((&ch, tail)) = name.split_first() {
        match pattern.split_first() {
            Some((b'*', rest)) => {
                star = Some((rest, name));
                pattern = rest;
            }
            Some((&p, rest)) if p == b'?' || p.eq_ignore_ascii_case(&ch) => {
                name = tail;
                pattern = rest;
            }
            _ => {
                let Some((rest, [_, next @ ..])) = star else {
                    return false;
                };
                star = Some((rest, next));
                pattern = rest;
                name = next;
            }
        }
    }
    pattern.iter().all(|&b| b == b'*')
}

// Names have already been folded by the SPICE reader. Split at the last
// dot so metacharacters and dots in the formal are literal.
fn lineage(node: &str) -> Option<&str> {
    let (port, suffix) = node.rsplit_once('.')?;
    match suffix.as_bytes() {
        [b't' | b'n', digits @ ..]
            if !digits.is_empty() && digits.iter().all(u8::is_ascii_digit) =>
        {
            Some(port)
        }
        _ => None,
    }
}

// Read probes without evaluating the law or expanding local parameters.
// The expression scanner skips whole branch probes and preserves bus indices.
fn voltage_references(mut law: &str, pins: &mut Vec<String>) {
    while let Some(start) = law.find(|c: char| c.is_ascii_alphanumeric() || c == '_') {
        let rest = &law[start..];
        let (token, tail) = rest.split_at(expr::identifier_or_probe_len(rest));
        if let Some(pair) = token.strip_prefix(['v', 'V']).map(str::trim_start) {
            if pair.starts_with('(') {
                pins.extend(front::terminal_fields(pair).map(str::to_ascii_lowercase));
            }
        }
        law = tail;
    }
}

fn device(text: &str) -> Result<(char, Vec<String>)> {
    let (cmd, args) = cards::split(text);
    let kind = cmd.chars().next().unwrap_or('.').to_ascii_lowercase();
    if kind == 'w' {
        // As in front::w, assignments may occur between terminal groups.
        // Only a named RLGCMODEL selects a line. A switch's control branch,
        // model and optional initial state are all positional.
        let fields = front::grouped_fields(args, true)?;
        let mut rest = fields.as_slice();
        let mut line = false;
        let mut pins = Vec::new();
        while let Some((&field, tail)) = rest.split_first() {
            if let ["=", _, next @ ..] = tail {
                line |= field.eq_ignore_ascii_case("rlgcmodel");
                rest = next;
            } else {
                pins.extend(front::terminal_fields(field).map(str::to_ascii_lowercase));
                rest = tail;
            }
        }
        if !line {
            pins.truncate(2);
        }
        return Ok((kind, pins));
    }
    if matches!(kind, 'b' | 'e' | 'g' | 'r' | 'l') {
        let (p, n, tail) = devices::source_pair(cmd, args, "output")?;
        let mut pins = vec![p.to_ascii_lowercase(), n.to_ascii_lowercase()];
        if matches!(kind, 'e' | 'g') {
            pins.extend(
                devices::eg_control_pins(cmd, tail)?
                    .into_iter()
                    .map(str::to_ascii_lowercase),
            );
        }
        if pins.len() == 2 {
            voltage_references(tail, &mut pins);
        }
        return Ok((kind, pins));
    }
    let fields = front::comma_fields(args)?;
    let (pos, _) = front::parameters::split_assignments(&fields);
    let mut pins: Vec<_> = pos
        .iter()
        .flat_map(|s| front::terminal_fields(s))
        .map(str::to_ascii_lowercase)
        .collect();
    let count = match kind {
        'k' | '.' => 0,
        'm' | 's' | 't' => 4,
        'j' => 3,
        'q' => pins.len().saturating_sub(1).min(4),
        'n' | 'o' => pins.len().saturating_sub(1),
        'y' if pins.last().is_some_and(|s| s == "nport") => pins.len() - 1,
        'c' | 'd' | 'v' | 'i' | 'f' | 'h' | 'p' => 2,
        // Like an unresolved X, an unknown device can use any positional pin.
        _ => return Ok(('x', pins)),
    };
    pins.truncate(count);
    Ok((kind, pins))
}

#[test]
fn w_line_attaches_both_ends_of_a_subcircuit() -> Result<()> {
    crate::command_tests::isolated(&[], || {
        let path = Path::new("line.sp");
        for (element, open) in [
            ("W1 a 0 b 0 RLGCMODEL=m1 N=1 L=0.1", false),
            ("R9 a 0 50", true),
        ] {
            std::fs::write(
                path,
                format!("* matched line\n.subckt line a b\n{element}\n.ends\n\
                         .model m1 W MODELTYPE=RLGC N=1 Lo=250n Co=100p Ro=0 Go=0\nX1 in out line\n.end"),
            )?;
            let mut report = Report {
                rules: BTreeMap::from([(DISCONNECTED, Check::new(RULES[0], "erc", Exit::Ok))]),
                hits: BTreeMap::new(),
            };
            check(path, &[], &mut report)?;
            assert_eq!(
                report.hits.contains_key(&(DISCONNECTED, "line.b".into())),
                open
            );
            assert_eq!(report.hits.len(), usize::from(open));
        }
        Ok(())
    })
}

#[test]
fn w_terminals_exclude_assignments_and_switch_controls() -> Result<()> {
    for line in [
        "w1 a1 a2 ref b1 b2 ret n=2 RlgcModel = m1 l=1",
        "W1 (A1,A2,ref) RLGCMODEL=m1 (B1 B2 ret) N=2 L={len}",
    ] {
        let (kind, pins) = device(line)?;
        assert_eq!(pins, ["a1", "a2", "ref", "b1", "b2", "ret"]);
        let mut net = Network::default();
        net.add(kind, &pins);
        assert!(net.attached.contains("b2"));
        assert!(net.wires.values().all(|links| links.is_empty()));
        assert!(net.unresolved.is_empty());
    }
    assert_eq!(device("W1 A B Vsense rlgcmodel ON")?.1, ["a", "b"]);
    Ok(())
}

#[test]
fn behavioral_source_attaches_a_control_only_port() -> Result<()> {
    let (kind, pins) = device("B1 out 0 V=V(in)")?;
    let mut net = Network::default();
    net.add(kind, &pins);
    assert!(net.attached.contains("in"));
    assert!(net.wires["in"].is_empty());
    Ok(())
}

#[test]
fn source_controls_exclude_functions_branches_and_poly_coefficients() -> Result<()> {
    for source in [
        "B1 out 0 I={abs(V(A, b))+v (C(2))-i(Vsense)+myV(other)}",
        "E1 out 0 VALUE={V(a,b) + v(C(2))}",
        "G1 out 0 VALUE='v(a) + v(b,c(2))'",
    ] {
        assert_eq!(device(source)?.1, ["out", "0", "a", "b", "c(2)"]);
    }
    assert_eq!(device("E1 p 0 POLY(1) a b 0 1")?.1, ["p", "0", "a", "b"]);
    assert_eq!(
        device("G1 p 0 poly (2) (a,b) c d 0 1 2")?.1,
        ["p", "0", "a", "b", "c", "d"]
    );
    Ok(())
}

#[test]
fn unknown_device_preserves_later_opaque_terminals() -> Result<()> {
    let (kind, pins) = device("Z1 a b c model m=1")?;
    let mut net = Network::default();
    net.add(kind, &pins);
    assert!(net.attached.contains("c") && net.unresolved.contains("c"));
    assert!(net.wires["c"].is_empty());
    Ok(())
}

// Representatives refer to other formals, never to a private child net.
// Projecting this information once per definition avoids expanding arrays.
struct Terminal {
    wire: usize,
    channel: usize,
    attached: bool,
    non_bulk: bool,
    non_bulk_non_cap: bool,
    rl: BTreeSet<usize>,
    global: bool,
    unresolved: bool,
}

#[derive(Default)]
struct Network<'a> {
    wires: Graph<'a>,
    channels: Graph<'a>,
    attached: BTreeSet<&'a str>,
    non_bulk: BTreeSet<&'a str>,
    non_bulk_non_cap: BTreeSet<&'a str>,
    globals: BTreeSet<&'a str>,
    unresolved: BTreeSet<&'a str>,
    rl: Vec<(&'a str, &'a str)>,
}

impl<'a> Network<'a> {
    fn add(&mut self, kind: char, pins: &'a [String]) {
        for (i, pin) in pins.iter().enumerate() {
            self.wires.entry(pin).or_default();
            if kind != 'c' {
                self.attached.insert(pin);
            }
            if kind != 'm' || i != 3 {
                self.non_bulk.insert(pin);
                if kind != 'c' {
                    self.non_bulk_non_cap.insert(pin);
                }
            }
        }
        match (kind, pins) {
            ('x', _) => self.unresolved.extend(pins.iter().map(String::as_str)),
            // Voltage controls count as attached, but only the first pair conducts.
            ('r' | 'l' | 'v', [a, b, ..]) => {
                link(&mut self.wires, a, b);
                if kind != 'v' && a != b {
                    self.rl.push((a, b));
                }
            }
            ('m', [d, _, s, ..]) => link(&mut self.channels, d, s),
            _ => (),
        }
    }

    fn child(&mut self, pins: &'a [String], child: Option<&Vec<Terminal>>) {
        let Some(child) = child.filter(|c| c.len() == pins.len()) else {
            // Unresolved wrappers are opaque. Do not guess which pin is bulk.
            self.add('x', pins);
            return;
        };
        for (pin, info) in pins.iter().zip(child) {
            link(&mut self.wires, pin, &pins[info.wire]);
            link(&mut self.channels, pin, &pins[info.channel]);
            if info.attached {
                self.attached.insert(pin);
            }
            if info.non_bulk {
                self.non_bulk.insert(pin);
            }
            if info.non_bulk_non_cap {
                self.non_bulk_non_cap.insert(pin);
            }
            for &other in &info.rl {
                self.rl.push((pin, &pins[other]));
            }
            if info.global {
                self.globals.insert(pin);
            }
            if info.unresolved {
                self.unresolved.insert(pin);
            }
        }
    }
}

fn components<'a>(graph: &Graph<'a>) -> BTreeMap<&'a str, &'a str> {
    let mut roots = BTreeMap::new();
    for &pin in graph.keys() {
        if !roots.contains_key(pin) {
            for node in reach(graph, [pin]) {
                roots.insert(node, pin);
            }
        }
    }
    roots
}

fn note(message: &str) {
    if outcome::json() {
        outcome::report().diagnostic("pex_ports", "note", message);
    } else {
        eprintln!("note: {message}");
    }
}

fn evaluate<'a>(
    scope: &'a front::PortScope<'_>,
    mut net: Network<'a>,
    ignored: &[String],
    matched: &mut [bool],
    report: &mut Report,
) -> Vec<Terminal> {
    let ports: BTreeMap<_, _> = scope
        .ports
        .iter()
        .enumerate()
        .map(|(i, name)| (name.as_str(), i))
        .collect();
    for &port in ports.keys() {
        net.wires.entry(port).or_default();
    }
    let wire = components(&net.wires);
    let roots = |pins: &BTreeSet<&str>| {
        pins.iter()
            .filter_map(|p| wire.get(p).copied())
            .collect::<BTreeSet<_>>()
    };
    // Capacitors are non-bulk terminals on an orphan, but cannot prove
    // that the formal still has a non-capacitive device connection.
    let non_bulk = roots(&net.non_bulk);
    let non_bulk_non_cap = roots(&net.non_bulk_non_cap);
    let mut extracted = BTreeSet::new();
    let mut rl = BTreeMap::<_, BTreeSet<usize>>::new();
    for (a, b) in net.rl {
        if a != b {
            if let Some(port) = lineage(a).filter(|&p| lineage(b) == Some(p)) {
                extracted.insert(port);
            }
            // Only a direct R/L element between two formals can establish
            // this evidence in the parent. A V source is only a wire.
            if let Some(&j) = ports.get(b).filter(|_| ports.contains_key(a)) {
                rl.entry(a).or_default().insert(j);
            }
        }
    }
    let globals = roots(&net.globals);
    let unresolved = roots(&net.unresolved);
    let mut anchored: BTreeSet<_> = ports.keys().map(|p| wire[p]).collect();
    anchored.extend(&globals);
    let mut candidates = BTreeMap::<_, Vec<_>>::new();
    // One port attached to its own lineage proves extraction for every port.
    let mut proven = false;
    for (&node, &root) in &wire {
        if let Some(port) = lineage(node).filter(|p| ports.contains_key(p)) {
            proven |= root == wire[port];
            if !anchored.contains(root) && non_bulk.contains(root) {
                candidates.entry(port).or_default().push(node);
            }
        }
    }
    // Channel paths can explain a simulation result but are never wires.
    for (&node, &root) in &wire {
        link(&mut net.channels, node, root);
    }
    let channel = components(&net.channels);
    let mut wire_pin = BTreeMap::new();
    let mut channel_pin = BTreeMap::new();
    let mut summary = Vec::new();
    for (i, port) in scope.ports.iter().map(String::as_str).enumerate() {
        let root = wire[port];
        summary.push(Terminal {
            wire: *wire_pin.entry(root).or_insert(i),
            channel: *channel_pin.entry(channel[port]).or_insert(i),
            attached: net.attached.contains(port),
            non_bulk: non_bulk.contains(root),
            non_bulk_non_cap: non_bulk_non_cap.contains(root),
            rl: rl.remove(port).unwrap_or_default(),
            global: globals.contains(root),
            unresolved: unresolved.contains(root),
        });
        let mut waived = false;
        for (pattern, used) in ignored.iter().zip(&mut *matched) {
            if matches(pattern, port) {
                *used = true;
                waived = true;
            }
        }
        if waived {
            continue;
        }
        let object = format!("{}.{port}", scope.name);
        let disconnected = report.rules.contains_key(&DISCONNECTED) && !net.attached.contains(port);
        let mut nodes = candidates.remove(port).unwrap_or_default();
        if !report.rules.contains_key(&ISOLATED) {
            nodes.clear();
        } else if !nodes.is_empty()
            && !proven
            && non_bulk_non_cap.contains(root)
            && !extracted.contains(port)
        {
            note(&format!("{object}: lineage unproven"));
            nodes.clear();
        }
        let isolated = !nodes.is_empty();
        if !disconnected && !isolated {
            continue;
        }
        let mut names = Vec::new();
        for (rule, hit) in [(DISCONNECTED, disconnected), (ISOLATED, isolated)] {
            if hit {
                report.rules.get_mut(&rule).unwrap().exit = Exit::Fail;
                names.push(RULES[rule - DISCONNECTED]);
            }
        }
        let fragments = nodes.iter().map(|n| wire[n]).collect::<BTreeSet<_>>().len();
        let mut message = format!(
            "{object} not connected in this netlist (extractor_name), {fragments} fragment{}",
            if fragments == 1 { "" } else { "s" }
        );
        if isolated {
            let shown = nodes.len().min(16);
            message.push_str(&format!(" [{}]", nodes[..shown].join(", ")));
            if nodes.len() > shown {
                message.push_str(&format!(" +{} more", nodes.len() - shown));
            }
            if nodes.iter().any(|n| channel[n] == channel[port]) {
                message.push_str(" (note: MOS D/S bridge)");
            }
            if nodes.iter().any(|n| unresolved.contains(wire[n])) {
                message.push_str(" (note: unresolved terminal roles)");
            }
        }
        let code = names[0];
        let mut check = Check::new(format!("{}({object})", names.join("+")), code, Exit::Fail);
        outcome::report().diagnostic_at(
            code,
            "error",
            Located::new(scope.source, &object, None),
            &message,
        );
        check.reason = Some(message);
        check.object = Some(object.clone());
        report.hits.insert(
            (if disconnected { DISCONNECTED } else { ISOLATED }, object),
            check,
        );
    }
    summary
}

pub(super) fn check(path: &Path, ignored: &[String], report: &mut Report) -> Result<()> {
    let mut cards = cards::Cards::load(path)?;
    // Bind calls before collecting pins. A control can be introduced by
    // the function body or disappear with an unused actual argument.
    cards.expand_functions()?;
    let lines = cards.spice_lines()?;
    let scopes = front::port_scopes(lines)?;
    let mut globals = front::global_nodes(lines);
    globals.extend(["0".into(), "gnd".into()]);
    let mut summaries = BTreeMap::new();
    let mut matched = vec![false; ignored.len()];
    for (id, scope) in scopes {
        let devices = scope
            .devices
            .iter()
            .map(|line| device(&line.text))
            .collect::<Result<Vec<_>>>()?;
        let mut net = Network::default();
        for (kind, pins) in &devices {
            net.add(*kind, pins);
        }
        for (target, pins) in &scope.calls {
            net.child(pins, target.and_then(|id| summaries.get(&id)));
        }
        net.globals.extend(globals.iter().map(String::as_str));
        summaries.insert(id, evaluate(&scope, net, ignored, &mut matched, report));
    }
    for (pattern, used) in ignored.iter().zip(matched) {
        if !used {
            note(&format!("--ignore-port {pattern} matched no declared port"));
        }
    }
    Ok(())
}
