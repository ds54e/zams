//! Cut one control net at a time in the signal graph. Every measurement
//! rebuilds the original deck, leaving all other feedback paths closed.
use super::*;
use crate::devices::{BehaviorKind, Control, Extra};
use crate::{json_number as num, outcome, quoted, Exit};
use std::collections::BTreeSet;
use zams_solve::SpiceElement;
use zams_solve::{sparse_lu::CscPattern, FeedbackBias, Node, GROUND};

#[derive(Clone, Copy)]
struct Edge {
    from: usize,
    to: usize,
    kind: char,
    // Anonymous extraction links have no card in the deck to edit.
    device: Option<usize>,
    pin: Option<usize>,
}

impl Edge {
    fn control(self) -> Option<(usize, usize)> {
        self.device.zip(self.pin)
    }
}

fn find_cuts(
    deck: &LoadedDeck,
    devices: &[SpiceElement],
    c: &Circuit,
    bias: &FeedbackBias,
    skipped: &mut Vec<String>,
) -> Result<Vec<Cut>> {
    let (mut native, mut bipolar) = (0, 0);
    let mut mos1 = c.mos1_points(&bias.x);
    let mut channels = Vec::new();
    let mut edges = Vec::new();
    let mut link = |from: Node, to: Node, kind, device, pin| {
        if from == GROUND || to == GROUND || bias.pinned[from.0] || bias.pinned[to.0] {
            return;
        }
        edges.push(Edge {
            from: from.0,
            to: to.0,
            kind,
            device,
            pin,
        });
    };
    for (device, e) in devices.iter().enumerate() {
        let nodes: Vec<_> = e
            .nodes
            .iter()
            .map(|name| c.node(name).unwrap_or(GROUND))
            .collect();
        let mut add = |i: usize, j: usize, pin| link(nodes[i], nodes[j], e.kind, Some(device), pin);
        // Test the individual stamp before summation. A feedback resistor
        // can cancel the entire forward transconductance in the Jacobian.
        let gm = match e.kind {
            'm' | 'n' if crate::deck::osdi_instance(deck, e) && device < deck.elements().len() => {
                let i = native;
                native += 1;
                // Some descriptors expose no gm. Retain the structural edge
                // and let the measured return ratio account for the model.
                c.info_opvars(i, &bias.x, ["gm"])?[0]
            }
            'm' if deck.builtin_bsim4_instance(e) => None,
            'm' => Some(mos1.next().ok_or("missing MOS1 stamp")??.gm),
            'q' => {
                bipolar += 1;
                Some(c.bjt_point(bipolar - 1, &bias.x)?.gm)
            }
            'e' | 'g' => e.args.first().map(|g| crate::expr::scalar(g)).transpose()?,
            _ => None,
        };
        let unsupported = |reason: &str| {
            format!(
                r#"{{"device":{},"reason":{}}}"#,
                quoted(&e.name),
                quoted(reason)
            )
        };
        match e.kind {
            kind if multiport(kind) => {
                // A line or transformer can carry a signal even when both
                // return terminals are grounded. A bidirectional tree suffices
                // for reachability. Leave transmission and polarity to Tian.
                let mut live = nodes
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &v)| (v != GROUND && !bias.pinned[v.0]).then_some(i));
                if let Some(first) = live.next() {
                    for other in live {
                        add(first, other, None);
                        add(other, first, None);
                    }
                }
            }
            // Switches stamp a finite resistance between their first two
            // terminals. The frozen control has no small-signal gain.
            kind if passive_link(kind) && nodes.len() >= 2 => {
                add(0, 1, None);
                add(1, 0, None);
            }
            'b' | 'f' | 'h' => {
                skipped.push(unsupported("behavioral or current control is unsupported"))
            }
            'g' | 'e' | 'a' if nodes.len() == 4 && gm != Some(0.) && nodes[2] != nodes[3] => {
                for i in [2, 3] {
                    for j in [0, 1] {
                        add(i, j, Some(i));
                    }
                }
            }
            'n' if nodes.len() < 3 => skipped.push(unsupported("unsupported OSDI terminals")),
            'm' | 'n' | 'j' | 'q' if nodes.len() >= 3 => {
                // Intrinsic output conductance and source degeneration.
                add(0, 2, None);
                add(2, 0, None);
                if gm != Some(0.) && nodes[1] != nodes[0] && nodes[1] != nodes[2] {
                    channels.push((device, nodes[0], nodes[2]));
                    add(1, 0, Some(1));
                    add(1, 2, Some(1));
                }
            }
            _ => (),
        }
    }
    // Pin binding moves controls and outputs to separate extraction nodes.
    // Follow the stamped impedances without merging nodes or stamping twice.
    if let Some(rc) = &deck.parasitics {
        let node = |name| {
            c.node(name)
                .ok_or_else(|| format!("unknown parasitic node {name}"))
        };
        for (kind, p, n) in rc.passive_links() {
            let (p, n) = (node(p)?, node(n)?);
            link(p, n, kind, None, None);
            link(n, p, kind, None, None);
        }
    }
    // A passive return from drain to source can close a common-gate
    // loop even when the gate is AC ground. Exclude channel conductances
    // themselves so a differential pair does not invent a return path.
    let passive: Vec<_> = edges
        .iter()
        .copied()
        .filter(|e| passive_link(e.kind))
        .collect();
    let passive_nets = components(&passive, bias.x.len());
    for (device, d, s) in channels {
        if d != s && d != GROUND && s != GROUND && passive_nets[d.0] == passive_nets[s.0] {
            skipped.push(format!(
                r#"{{"device":{},"reason":"unsupported source or emitter feedback"}}"#,
                quoted(&devices[device].name)
            ));
        }
    }
    // A capacitor between two driven outputs can compensate successive
    // stages (Miller feedback). It is not a shared gate feed. Exclude it
    // only from input grouping, retaining it in the loop and bypass checks.
    let mut driven = vec![false; bias.x.len()];
    for e in &edges {
        if e.pin.is_some() {
            driven[e.to] = true;
        }
    }
    let mut feeds = passive;
    feeds.retain(|e| !(e.kind == 'c' && driven[e.from] && driven[e.to]));
    let input_nets = components(&feeds, bias.x.len());
    Ok(cuts(edges, &input_nets, devices, c))
}

struct Cut {
    // Physical terminals at one common injection node. A resistive
    // network may have parallel controls but no single supported port.
    port: Option<Vec<(usize, usize)>>,
    device: usize,
    pin: usize,
    group: usize,
    members: BTreeSet<usize>,
}

fn components(edges: &[Edge], n: usize) -> Vec<usize> {
    let mut arcs: Vec<_> = edges.iter().map(|e| (e.from, e.to)).collect();
    arcs.sort_unstable();
    arcs.dedup();
    let mut pattern = CscPattern {
        n,
        col_ptr: vec![0; n + 1],
        row_idx: Vec::with_capacity(arcs.len()),
    };
    for (i, j) in arcs {
        pattern.col_ptr[i + 1] += 1;
        pattern.row_idx.push(j);
    }
    for i in 0..n {
        pattern.col_ptr[i + 1] += pattern.col_ptr[i];
    }
    let mut group = vec![0; n];
    for (id, component) in pattern.diagonal_blocks().into_iter().enumerate() {
        for i in component {
            group[i] = id;
        }
    }
    group
}

fn interconnect(kind: char) -> bool {
    matches!(kind, 'r' | 'l' | 'v')
}

fn multiport(kind: char) -> bool {
    matches!(kind, 't' | 'o' | 'k' | 'w' | 'y')
}

fn passive_link(kind: char) -> bool {
    interconnect(kind) || multiport(kind) || matches!(kind, 'c' | 'd' | 's')
}

/// Move separate gate contacts to their shared feed. Keep each series
/// impedance in the circuit and move bypass capacitors with it. Never
/// short distinct gate nodes just because they are DC-connected.
fn gate_port(
    devices: &[SpiceElement],
    controls: &BTreeSet<(usize, usize)>,
    edges: &[Edge],
    c: &Circuit,
    n: usize,
) -> Option<Vec<(usize, usize)>> {
    let inputs = controls
        .iter()
        .map(|&(i, pin)| c.node(&devices[i].nodes[pin]).map(|node| node.0))
        .collect::<Option<BTreeSet<_>>>()?;
    if inputs.len() == 1 {
        return Some(controls.iter().copied().collect());
    }

    // Each interconnect has both directions in the signal graph. Every
    // gate must lead directly to the same unpinned junction.
    let mut junction = None;
    let mut connected = BTreeSet::new();
    for e in edges {
        if interconnect(e.kind) && inputs.contains(&e.from) {
            if junction.replace(e.to).is_some_and(|other| other != e.to) {
                return None;
            }
            connected.insert(e.from);
        }
    }
    let feed = junction?;
    if connected != inputs {
        return None;
    }

    // Remove both directions of every direct contact for the connectivity
    // check. An indirect RC bypass can still close the loop around the probe.
    let mut port = Vec::new();
    let mut remaining = Vec::new();
    for &e in edges {
        if !passive_link(e.kind) {
            continue;
        }
        if e.from == feed && inputs.contains(&e.to) {
            // A common port must be movable in its entirety. An extracted
            // contact cannot be split by editing a deck or extra terminal.
            // A multiport edge represents a path, not a movable contact.
            if multiport(e.kind) {
                return None;
            }
            let device = e.device?;
            let pin = usize::from(c.node(&devices[device].nodes[0])?.0 != feed);
            port.push((device, pin));
        } else if !(e.to == feed && inputs.contains(&e.from)) {
            remaining.push(e);
        }
    }
    let groups = components(&remaining, n);
    if inputs.iter().any(|&gate| groups[gate] == groups[feed]) {
        return None;
    }
    Some(port)
}

fn cuts(
    mut edges: Vec<Edge>,
    input_nets: &[usize],
    devices: &[SpiceElement],
    c: &Circuit,
) -> Vec<Cut> {
    let n = input_nets.len();
    let mut result = Vec::new();
    let original = components(&edges, n);
    let mut groups = original.clone();
    let mos = |e: &Edge| matches!(e.kind, 'm' | 'n' | 'j');
    // Prefer a gate sharing a VCVS input over the downstream buffered
    // gate, regardless of transistor order in the deck.
    let buffer_inputs: BTreeSet<_> = edges
        .iter()
        .filter(|e| e.kind == 'e' && original[e.from] == original[e.to])
        .map(|e| e.from)
        .collect();
    edges.sort_by_key(|e| !(mos(e) && buffer_inputs.contains(&e.from)));
    // A control lies on a cycle iff its endpoints share an SCC.
    while let Some((edge, control)) = edges
        .iter()
        .filter(|e| groups[e.from] == groups[e.to])
        .find_map(|e| e.control().map(|control| (*e, control)))
    {
        let group = original[edge.from];
        let members = edges
            .iter()
            .filter(|e| groups[e.from] == groups[edge.from] && groups[e.to] == groups[edge.from])
            .filter_map(|e| e.device)
            .collect();
        // A shared control node is one physical port. Group active MOS
        // gates by their input network even when cascodes, capacitors
        // or separate loads split their drains.
        let mut parallel = BTreeSet::new();
        for other in &edges {
            let Some(control) = other.control() else {
                continue;
            };
            if groups[other.from] != groups[other.to] {
                continue;
            }
            if other.from == edge.from
                || (mos(&edge) && mos(other) && input_nets[other.from] == input_nets[edge.from])
            {
                parallel.insert(control);
            }
        }
        let port = gate_port(devices, &parallel, &edges, c, n);
        edges.retain(|e| {
            e.control()
                .is_none_or(|control| !parallel.contains(&control))
        });
        let (device, pin) = port.as_ref().map_or(control, |p| p[0]);
        result.push(Cut {
            port,
            device,
            pin,
            group,
            members,
        });
        groups = components(&edges, n);
    }
    result
}

// The front end retains some sources outside SpiceDeck. Keep the
// indices aligned with extra so each cut edits the corresponding terminals.
fn terminals(deck: &LoadedDeck) -> Vec<SpiceElement> {
    let mut devices = deck.elements().to_vec();
    let inductors: BTreeMap<_, _> = deck
        .elements()
        .iter()
        .filter(|e| e.kind == 'l')
        .map(|e| (e.name.as_str(), &e.nodes))
        .collect();
    for (extra, location) in &deck.extra {
        let (kind, name, nodes) = match extra {
            Extra::Linear {
                name,
                p,
                n,
                voltage,
                gain,
                control: Control::Voltage { p: a, n: b, .. },
                ..
            } if *gain != 0. => (
                if *voltage { 'e' } else { 'g' },
                name.clone(),
                vec![p.clone(), n.clone(), a.clone(), b.clone()],
            ),
            Extra::Linear {
                name,
                control: Control::Current(_),
                voltage,
                ..
            } => (if *voltage { 'h' } else { 'f' }, name.clone(), vec![]),
            Extra::Behavior {
                name,
                kind: BehaviorKind::Current | BehaviorKind::Voltage | BehaviorKind::Relay(_),
                ..
            } => ('b', name.clone(), vec![]),
            Extra::Laplace {
                name, p, n, input, ..
            } => (
                'a',
                name.clone(),
                vec![p.clone(), n.clone(), input[0].clone(), input[1].clone()],
            ),
            Extra::CurrentSwitch { name, pins, .. } => ('s', name.clone(), pins.to_vec()),
            Extra::Mutual(name, a, b, k) if *k != 0. => (
                'k',
                name.clone(),
                [a, b]
                    .into_iter()
                    .filter_map(|l| inductors.get(l.as_str()))
                    .flat_map(|pins| pins.iter().cloned())
                    .collect(),
            ),
            Extra::Mos1(pins, _, name, _) => ('m', name.clone(), pins.to_vec()),
            Extra::Resistor(name, pins, _) => ('r', name.clone(), pins.to_vec()),
            _ => (' ', String::new(), Vec::new()),
        };
        devices.push(SpiceElement {
            kind,
            name,
            nodes,
            location: location.clone(),
            args: vec![],
            ac: None,
            multiplier: 1.,
        });
    }
    // These are assembled after the deck and cannot be probe contacts.
    for (kind, name, pins) in deck
        .rf
        .lines
        .iter()
        .map(|line| ('w', line.name.as_str(), line.pins.as_slice()))
        .chain(deck.nports.iter().map(|port| {
            let (name, pins) = port.terminals();
            ('y', name, pins)
        }))
    {
        devices.push(SpiceElement {
            kind,
            name: name.to_owned(),
            nodes: pins.to_vec(),
            location: None,
            args: vec![],
            ac: None,
            multiplier: 1.,
        });
    }
    devices
}

fn probe_circuit(deck: &mut LoadedDeck, cut: &Cut, name: &str) -> Result<Circuit> {
    let count = deck.elements().len();
    let mut modified = deck.base.clone();
    let port = format!("{name}_port");
    let mut original = None;
    let contacts = cut
        .port
        .as_ref()
        .ok_or("parallel controls have no common probe port on deck terminals")?;
    for &(i, pin) in contacts {
        if i < count {
            original = Some(modified.split_loop_pin(i, pin, &port)?);
        }
    }
    fn control(extra: &mut Extra, pin: usize) -> &mut String {
        match extra {
            Extra::Linear {
                control: Control::Voltage { p, n, .. },
                ..
            } => {
                if pin == 2 {
                    p
                } else {
                    n
                }
            }
            Extra::Laplace { input, .. } => &mut input[pin - 2],
            Extra::Mos1(pins, ..) => &mut pins[pin],
            Extra::Resistor(_, pins, _) | Extra::CurrentSwitch { pins, .. } => &mut pins[pin],
            _ => unreachable!("only control edges can be cut"),
        }
    }
    let mut saved = Vec::new();
    for &(i, pin) in contacts {
        if i >= count {
            let node = control(&mut deck.extra[i - count].0, pin);
            saved.push((i, pin, std::mem::replace(node, port.clone())));
        }
    }
    let builder = deck.builder_from(&modified);
    for (i, pin, node) in saved {
        original.get_or_insert_with(|| node.clone());
        *control(&mut deck.extra[i - count].0, pin) = node;
    }
    let original = original.ok_or("empty probe")?;
    let mut builder = builder?;
    let p = builder.node(&original);
    let n = builder.node(&port);
    builder.named_voltage(name, p, n, zams_solve::Source::Dc(0.), Default::default())?;
    deck.finish_circuit(builder)
}

fn measure(
    deck: &mut LoadedDeck,
    c: &Circuit,
    x: &[f64],
    cut: &Cut,
    hz: &[f64],
    workers: usize,
) -> Result<String> {
    let name = (0..)
        .map(|i| format!("v_zams_loop_{i}"))
        .find(|name| c.node(&format!("{name}_port")).is_none() && c.branch(name).is_none())
        .unwrap();
    let mut test = probe_circuit(deck, cut, &name)?;
    let y = test.operating_point(None, None, &Backend::Auto)?;
    let [rel, ia, va] = c.newton_tolerances();
    let nodes = c
        .named_voltages()
        .map(|(name, n)| (name, n, test.node(name), va));
    let branches = c
        .named_branches()
        .map(|(name, n)| (name, n, test.branch(name), ia));
    for (name, old, new, tol) in nodes.chain(branches) {
        let a = voltage(x, old);
        let b = voltage(&y, new.ok_or("probe removed original unknown")?);
        if (a - b).abs() > 10. * (tol + rel * a.abs().max(b.abs())) {
            return Err(format!("probe changed bias at {name}").into());
        }
    }
    let sweep = |grid: &[f64]| test.stb_sweep_with_workers(grid, &name, workers, &Backend::Auto);
    let dc = sweep(&[0.]).ok().map(|p| p[0].return_ratio.re);
    let [ug, pm, pc, gm] = lti::StabilityTrace::lowest_margins(hz, sweep)?.map(num);
    Ok(format!(
        r#""dc_gain":{},"dc_gain_db":{},"unity_gain_hz":{ug},"phase_margin_deg":{pm},"phase_crossing_hz":{pc},"gain_margin_db":{gm}"#,
        num(dc),
        num(dc.map(|v| 20. * v.abs().log10()))
    ))
}

pub(super) fn run(
    mut deck: LoadedDeck,
    flags: &Flags,
    workers: usize,
    mut out: impl Write,
) -> Result<()> {
    for key in ["--periodic", "--diff-probes", "--probe", "--raw-out"] {
        if flags.contains_key(key) {
            return Err(format!("{key} conflicts with --loops").into());
        }
    }
    let max = if flags.contains_key("--max-loops") {
        count(flags, "--max-loops")? as usize
    } else {
        32
    };
    let json = json_format(flags)?;
    let hz = if deck.stb.is_some()
        || ["--start", "--stop", "--scale", "--points"]
            .iter()
            .any(|k| flags.contains_key(*k))
    {
        prepare_sweep(&deck, "stb", flags)?
    } else if deck.ac.is_some() {
        prepare_sweep(&deck, "ac", flags)?
    } else {
        fixed_grid(1., 1e12, 1201, true)?
    };
    outcome::phase(Exit::Input);
    let c = deck.circuit()?;
    outcome::phase(Exit::Exec);
    let bias = c.feedback_bias()?;
    let devices = terminals(&deck);
    let mut measured = Vec::new();
    let mut skipped = Vec::new();
    let cuts = find_cuts(&deck, &devices, &c, &bias, &mut skipped)?;
    for (id, cut) in cuts.iter().enumerate() {
        let e = &devices[cut.device];
        let pin = match (e.kind, cut.pin) {
            ('m' | 'n' | 'j', _) => "gate",
            ('q', _) => "base",
            ('r' | 'l' | 'v' | 'd' | 'c' | 's', 0) => "positive",
            ('r' | 'l' | 'v' | 'd' | 'c' | 's', _) => "negative",
            (_, 2) => "control+",
            _ => "control-",
        };
        let at = e.location.as_ref();
        let file = at.map_or("null".into(), |a| quoted(&a.file.to_string_lossy()));
        let line = at.map_or("null".into(), |a| a.line.to_string());
        let members = cut
            .members
            .iter()
            .map(|&i| quoted(&devices[i].name))
            .collect::<Vec<_>>()
            .join(",");
        let companions = cuts
            .iter()
            .enumerate()
            .filter(|(j, other)| *j != id && other.group == cut.group)
            .map(|(j, _)| j.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let info = format!(
            r#""id":{id},"break_pin":{{"device":{},"terminal":"{pin}","node":{},"file":{file},"line":{line}}},"members":[{members}],"coupled":{},"companions":[{companions}]"#,
            quoted(&e.name),
            quoted(&e.nodes[cut.pin]),
            !companions.is_empty()
        );
        let result = if id >= max {
            Err("--max-loops reached".into())
        } else {
            measure(&mut deck, &c, &bias.x, cut, &hz, workers)
        };
        match result {
            Ok(data) => measured.push(format!("{{{info},{data}}}")),
            Err(e) => skipped.push(format!(r#"{{{info},"reason":{}}}"#, quoted(&e.to_string()))),
        }
    }
    if !skipped.is_empty() {
        outcome::report().record(Exit::Inconclusive, "some feedback loops were not analyzed");
    }
    if json {
        writeln!(
            out,
            r#"{{"method":"tian","loops":[{}],"not_analyzed":[{}]}}"#,
            measured.join(","),
            skipped.join(",")
        )?;
    } else {
        writeln!(
            out,
            "found {} feedback loops (Tian), {} not analyzed",
            cuts.len(),
            skipped.len()
        )?;
        for entry in measured.into_iter().chain(skipped) {
            writeln!(out, "{entry}")?;
        }
    }
    Ok(())
}
