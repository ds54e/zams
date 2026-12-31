//! Cut one control net at a time in the signal graph. Every measurement
//! rebuilds the original deck, leaving all other feedback paths closed.
use super::*;
use crate::devices::{BehaviorKind, Control, Extra};
use crate::expr::Expr;
use crate::{json_number as num, outcome, quoted, Exit};
use std::collections::BTreeSet;
use zams_solve::SpiceElement;
use zams_solve::{sparse_lu::CscPattern, FeedbackBias, Node, GROUND};

#[derive(Clone, Copy)]
struct Edge {
    from: usize,
    to: usize,
    // Classify MOS edges as 'm' and other OSDI edges as 'n' regardless
    // of the instance prefix used in the deck.
    kind: char,
    // Anonymous extraction links have no card in the deck to edit.
    device: Option<usize>,
    pin: Option<usize>,
}

impl Edge {
    fn control(self) -> Option<(usize, usize)> {
        self.device.zip(self.pin)
    }

    fn mos_gate(self) -> bool {
        self.kind == 'm' && self.pin == Some(1)
    }

    // Both halves of an inverter share one control. Match actual nets
    // as well as the component of the plate currently being checked.
    fn parallel_mos(self, [d, g, s]: [Node; 3], plate: Node, original: &[usize]) -> bool {
        d != s
            && self.mos_gate()
            && self.from == g.0
            && (self.to == d.0 || self.to == s.0)
            && original[self.to] == original[plate.0]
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
    let mut gate_caps = Vec::new();
    let mut tied_caps = BTreeMap::new();
    let live = |p: Node| p != GROUND && !bias.pinned[p.0];
    let mut edges = Vec::new();
    let mut link = |from: Node, to: Node, kind, device, pin| {
        if !live(from) || !live(to) {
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
    // Keep cut indices in the editable deck while consuming model
    // iterators in circuit order. Extra sources are appended last.
    let count = deck.elements().len();
    let order = deck.assembly_order().into_iter().map(|(i, _)| i);
    for device in order.chain(count..devices.len()) {
        let e = &devices[device];
        let nodes = e
            .nodes
            .iter()
            .map(|name| {
                c.node(name)
                    .ok_or_else(|| format!("{}: unknown loop terminal {name}", e.name))
            })
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let mut check_gate_caps = |[d, g, s, _]: [Node; 4]| {
            if live(g) && (live(d) || live(s)) {
                gate_caps.push((device, d, g, s));
                if d == s {
                    tied_caps.insert(device, (g.0, d.0));
                }
            }
        };
        let unsupported = |reason: &str| {
            format!(
                r#"{{"device":{},"reason":{}}}"#,
                quoted(&e.name),
                quoted(reason)
            )
        };
        // Test the individual stamp before summation. A feedback resistor
        // can cancel the entire forward transconductance in the Jacobian.
        let mut edge_kind = e.kind;
        let mut body_control = true;
        let gm = match e.kind {
            'm' | 'n' if crate::deck::osdi_instance(deck, e) && device < deck.elements().len() => {
                let i = native;
                native += 1;
                let Some(pins) = c.osdi_mos_terminals(i) else {
                    // A Verilog-A voltage input has a zero current row but
                    // drives other rows through its G or C column. Never
                    // assume a MOS pin order for an arbitrary descriptor.
                    let n = nodes.len();
                    let stamp = c.osdi_pin_stamp(i, &bias.x);
                    let Some(stamp) = stamp
                        .ok()
                        .filter(|s| s.nodes.len() == n && s.g.len() == n * n)
                    else {
                        skipped.push(unsupported(
                            "unsupported OSDI internal or collapsed terminals",
                        ));
                        continue;
                    };
                    let coupled =
                        |r: usize, k: usize| stamp.g[r * n + k] != 0. || stamp.c[r * n + k] != 0.;
                    let mut control = false;
                    for (k, &from) in nodes.iter().enumerate() {
                        let input = !(0..n).any(|j| coupled(k, j));
                        for (r, &to) in nodes.iter().enumerate() {
                            if from != to && coupled(r, k) {
                                link(from, to, 'n', Some(device), input.then_some(k));
                                control |= input;
                            }
                        }
                    }
                    if !control {
                        skipped.push(unsupported("no identifiable OSDI voltage control"));
                    }
                    continue;
                };
                if nodes.as_slice() != pins {
                    skipped.push(unsupported("nonstandard OSDI MOS terminal order"));
                    continue;
                }
                check_gate_caps(pins);
                edge_kind = 'm';
                // Some descriptors expose no gm. Retain the structural edge
                // and let the measured return ratio account for the model.
                c.info_opvars(i, &bias.x, ["gm"])?[0]
            }
            'm' | 'n' if deck.builtin_bsim4_instance(e) => {
                edge_kind = 'm';
                if let Ok(pins) = nodes.as_slice().try_into() {
                    check_gate_caps(pins);
                }
                None
            }
            'm' => {
                let point = mos1.next().ok_or("missing MOS1 stamp")??;
                // A zero-gm MOS can still return a signal through its gate
                // capacitance. Use the actual reduced terminal stamp, keeping
                // these passive edges distinct from movable gate controls.
                if point.gm == 0. || nodes[0] == nodes[2] {
                    let caps = point.caps;
                    for (i, &from) in caps.nodes.iter().enumerate() {
                        for (j, &to) in caps.nodes.iter().enumerate() {
                            if from != to && caps.c[i * caps.nodes.len() + j] != 0. {
                                link(to, from, 'c', Some(device), None);
                            }
                        }
                    }
                    if nodes[0] == nodes[2] {
                        continue;
                    }
                }
                if nodes
                    .get(3)
                    .is_some_and(|&b| live(b) && b != nodes[0] && b != nodes[2])
                {
                    body_control = c.mos1_probe(&e.name).is_none_or(|probe| {
                        let m = probe.model();
                        let pins = m
                            .terminals
                            .map(|p| if p == GROUND { 0. } else { bias.x[p.0] });
                        m.channel_drive(&pins).gmbs != 0.
                    });
                }
                Some(point.gm)
            }
            'q' => {
                bipolar += 1;
                Some(c.bjt_point(bipolar - 1, &bias.x)?.gm)
            }
            'e' | 'g' => e.args.first().map(|g| crate::expr::scalar(g)).transpose()?,
            _ => None,
        };
        let mut add =
            |i: usize, j: usize, pin| link(nodes[i], nodes[j], edge_kind, Some(device), pin);
        match e.kind {
            kind if multiport(kind) => {
                // A line or transformer can carry a signal even when both
                // return terminals are grounded. A bidirectional tree suffices
                // for reachability. Leave transmission and polarity to Tian.
                let mut terminals = nodes
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &v)| live(v).then_some(i));
                if let Some(first) = terminals.next() {
                    for other in terminals {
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
            'g' | 'e' | 'a' if nodes.len() == 4 => {
                if gm != Some(0.) && nodes[2] != nodes[3] {
                    for i in [2, 3] {
                        for j in [0, 1] {
                            add(i, j, Some(i));
                        }
                    }
                }
            }
            'm' | 'n' if nodes.len() >= 3 && nodes[0] == nodes[2] => {
                // With D and S tied the gate is a capacitor plate, not
                // a transconductance probe. Retain structural coupling
                // for models without a MOS1 terminal matrix.
                for &plate in nodes.iter().skip(2) {
                    link(nodes[1], plate, 'c', Some(device), None);
                    link(plate, nodes[1], 'c', Some(device), None);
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
                if edge_kind == 'm'
                    && body_control
                    && nodes.len() >= 4
                    && nodes[3] != nodes[0]
                    && nodes[3] != nodes[2]
                {
                    add(3, 0, Some(3));
                    add(3, 2, Some(3));
                }
            }
            // Independent current drives and non-stamping placeholders
            // have no small-signal return path.
            'i' | ' ' => (),
            _ => skipped.push(unsupported("unsupported device terminals")),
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
    // A single gate can be probed separately from the MOS capacitor.
    // For parallel gates, check for an existing return before the capacitor
    // itself joins the plates.
    let mut deferred = Vec::new();
    if !tied_caps.is_empty() {
        retain_parallel_caps(&mut tied_caps, &edges);
        deferred = edges
            .extract_if(.., |e| {
                e.kind == 'c'
                    && e.device
                        .and_then(|i| tied_caps.get(&i))
                        .is_some_and(|&(_, plate)| e.from == plate || e.to == plate)
            })
            .collect();
    }
    // A gate cut moves Cgd and Cgs with the device. Adding a bare
    // reverse edge would make its own gm look like an external loop.
    // Disclose only paths through other stages outside existing loops.
    let original = components(&edges, bias.x.len());
    if !gate_caps.is_empty() {
        let mut paths = vec![vec![]; bias.x.len()];
        for e in &edges {
            let (from, to) = (original[e.from], original[e.to]);
            if from != to {
                paths[from].push((to, e));
            }
        }
        // Present skipped cuts in the order of the original devices.
        gate_caps.sort_unstable_by_key(|&(device, ..)| device);
        for (device, d, g, s) in gate_caps {
            // Either end of the channel can be the output. Report the
            // device only once when both ends share a component.
            for (plate, terminal) in [(d, "drain"), (s, "source")] {
                if !live(plate) {
                    continue;
                }
                let (a, b) = (original[plate.0], original[g.0]);
                let local = |e: &Edge| {
                    e.device == Some(device) || e.parallel_mos([d, g, s], plate, &original)
                };
                if a != b && external_path(&paths, a, b, local) {
                    skipped.push(format!(
                        r#"{{"device":{},"reason":"possible feedback through unmodeled gate-{terminal} capacitance"}}"#,
                        quoted(&devices[device].name)
                    ));
                    tied_caps.remove(&device);
                    break;
                }
            }
        }
    }
    // Only disclosed capacitors can be omitted. The others already lie
    // within an SCC, but may close a second loop after the first cut.
    edges.extend(
        deferred
            .into_iter()
            .filter(|e| e.device.is_some_and(|i| tied_caps.contains_key(&i))),
    );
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
    Ok(cuts(edges, &original, &input_nets, devices, c))
}

fn retain_parallel_caps(tied_caps: &mut BTreeMap<usize, (usize, usize)>, edges: &[Edge]) {
    // Exclude every tied capacitor before counting distinct gate drivers.
    let mut controls = BTreeMap::<_, BTreeSet<_>>::new();
    for e in edges.iter().filter(|e| e.mos_gate()) {
        if let Some(device) = e.device.filter(|id| !tied_caps.contains_key(id)) {
            controls.entry((e.from, e.to)).or_default().insert(device);
        }
    }
    tied_caps.retain(|_, pins| controls.get(pins).is_some_and(|drivers| drivers.len() > 1));
}

#[test]
fn tied_caps_never_count_as_parallel_drivers() {
    let gate = |id| Edge {
        from: 0,
        to: 1,
        kind: 'm',
        device: Some(id),
        pin: Some(1),
    };
    let caps = BTreeMap::from([(1, (0, 1)), (2, (0, 1))]);
    let mut split = caps.clone();
    // Even pin-1 leakage edges from both capacitors leave a single driver.
    retain_parallel_caps(&mut split, &[gate(0), gate(1), gate(2)]);
    assert!(split.is_empty());
    let mut pair = caps.clone();
    retain_parallel_caps(&mut pair, &[gate(0), gate(1), gate(2), gate(3)]);
    assert_eq!(pair, caps);
}

#[test]
fn parallel_mos_control_must_drive_the_checked_plate_component() {
    let [d, g, s] = [Node(0), Node(1), Node(2)];
    let source = Edge {
        from: g.0,
        to: s.0,
        kind: 'm',
        device: Some(1),
        pin: Some(1),
    };
    let separate = [0, 1, 2];
    assert!(source.parallel_mos([d, g, s], s, &separate));
    assert!(!source.parallel_mos([d, g, s], d, &separate));
    assert!(source.parallel_mos([d, g, s], d, &[0, 1, 0]));
    assert!(!source.parallel_mos([s, g, s], s, &separate));
    let capacitor = Edge {
        kind: 'c',
        pin: None,
        ..source
    };
    assert!(!capacitor.parallel_mos([d, g, s], s, &separate));
}

// Tarjan emits sinks first. Visit components in descending order so each
// is processed at most once and stop at the other plate.
fn external_path(
    paths: &[Vec<(usize, &Edge)>],
    a: usize,
    b: usize,
    local: impl Fn(&Edge) -> bool,
) -> bool {
    let target = a.min(b);
    let mut pending = BTreeSet::from([a.max(b)]);
    while let Some(node) = pending.pop_last() {
        if node == target {
            return true;
        }
        for &(next, edge) in &paths[node] {
            if next >= target && !local(edge) {
                pending.insert(next);
            }
        }
    }
    false
}

struct Cut {
    // Physical terminals at one common injection node. A resistive
    // network may have parallel controls but no single supported port.
    port: Option<Vec<(usize, usize)>>,
    device: usize,
    pin: usize,
    kind: char,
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
    matches!(kind, 't' | 'o' | 'k' | 'w' | 'y' | 'p')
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
            if devices[device].kind != e.kind {
                // An intrinsic capacitance cannot be moved on its own.
                return None;
            }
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
    original: &[usize],
    input_nets: &[usize],
    devices: &[SpiceElement],
    c: &Circuit,
) -> Vec<Cut> {
    let n = input_nets.len();
    let mut result = Vec::new();
    let mut groups = original.to_vec();
    let gate = |e: &Edge| e.mos_gate() || e.kind == 'j';
    // Prefer a gate sharing a VCVS input over the downstream buffered
    // gate, regardless of transistor order in the deck.
    let buffer_inputs: BTreeSet<_> = edges
        .iter()
        .filter(|e| e.kind == 'e' && original[e.from] == original[e.to])
        .map(|e| e.from)
        .collect();
    edges.sort_by_key(|e| !(gate(e) && buffer_inputs.contains(&e.from)));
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
                || (gate(&edge) && gate(other) && input_nets[other.from] == input_nets[edge.from])
            {
                parallel.insert(control);
            }
        }
        let port = gate_port(devices, &parallel, &edges, c, n);
        let (device, pin) = port.as_ref().map_or(control, |p| p[0]);
        let kind = edges
            .iter()
            .find(|e| e.control() == Some((device, pin)))
            .map_or(devices[device].kind, |e| e.kind);
        edges.retain(|e| {
            e.control()
                .is_none_or(|control| !parallel.contains(&control))
        });
        result.push(Cut {
            port,
            device,
            pin,
            kind,
            group,
            members,
        });
        groups = components(&edges, n);
    }
    result
}

// Only laws sensing their own terminals can be represented by a passive
// link. A remote control needs its own injection and must be disclosed.
fn local_law(expr: &Expr, name: &str, p: &str, n: &str) -> bool {
    let local = |e: &Expr| local_law(e, name, p, n);
    match expr {
        Expr::Number(_) | Expr::Time => true,
        Expr::Voltage(a, b) => [a, b].iter().all(|v| [p, n, "0"].contains(&v.as_str())),
        Expr::Current(branch) => branch == name,
        Expr::Neg(e) | Expr::Table(_, e) | Expr::Pwl(_, e) | Expr::Integral(_, e) => local(e),
        Expr::Op(_, lhs, rhs) => local(lhs) && local(rhs),
        Expr::Call(_, args) => args.iter().all(local),
        Expr::Name(_) | Expr::Input(_) => false,
    }
}

// The front end retains some sources outside SpiceDeck. Keep the
// indices aligned with extra so each cut edits the corresponding terminals.
fn terminals(deck: &LoadedDeck) -> Result<Vec<SpiceElement>> {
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
            // A zero-gain VCVS is still a short across its output pins.
            Extra::Linear {
                name,
                p,
                n,
                voltage,
                control: Control::Voltage { .. },
                ..
            } => (
                if *voltage { 'v' } else { 'i' },
                name.clone(),
                vec![p.clone(), n.clone()],
            ),
            Extra::FileSource {
                name,
                pins,
                voltage,
                ..
            } => (
                if *voltage { 'v' } else { 'i' },
                name.clone(),
                pins.to_vec(),
            ),
            Extra::Behavior {
                name,
                p,
                n,
                kind,
                expr,
                ..
            } => {
                let passive = |kind| {
                    if local_law(expr, name, p, n) {
                        (kind, name.clone(), vec![p.clone(), n.clone()])
                    } else {
                        ('b', name.clone(), vec![])
                    }
                };
                match kind {
                    BehaviorKind::Measurement => (' ', name.clone(), vec![]),
                    BehaviorKind::Voltage
                    | BehaviorKind::Current
                    | BehaviorKind::Relay(_)
                    | BehaviorKind::Poly { .. } => ('b', name.clone(), vec![]),
                    BehaviorKind::Resistance { .. } => passive('r'),
                    BehaviorKind::Charge => passive('c'),
                    BehaviorKind::Inductance | BehaviorKind::Flux => passive('l'),
                }
            }
            Extra::Laplace {
                name, p, n, input, ..
            } => (
                'a',
                name.clone(),
                vec![p.clone(), n.clone(), input[0].clone(), input[1].clone()],
            ),
            Extra::CurrentSwitch { name, pins, .. } => ('s', name.clone(), pins.to_vec()),
            Extra::Mutual(name, a, b, k) if *k != 0. => {
                let mut pins = Vec::new();
                for winding in [a, b] {
                    let nodes = inductors
                        .get(winding.as_str())
                        .ok_or_else(|| format!("{name}: missing winding {winding}"))?;
                    pins.extend_from_slice(nodes);
                }
                ('k', name.clone(), pins)
            }
            Extra::Mos1(pins, _, name, _) => ('m', name.clone(), pins.to_vec()),
            Extra::Resistor(name, pins, _) => ('r', name.clone(), pins.to_vec()),
            // Zero mutual coupling and bias hints do not stamp AC paths.
            Extra::Mutual(..) | Extra::Nodeset(..) => (' ', String::new(), Vec::new()),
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
        .chain(
            deck.rf
                .ports
                .iter()
                .map(|p| ('p', p.name.as_str(), p.pins.as_slice())),
        )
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
    Ok(devices)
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
        } else if matches!(deck.extra[i - count].0, Extra::Behavior { .. }) {
            return Err("cannot move a behavioral contact independently of its law".into());
        }
    }
    fn control(extra: &mut Extra, pin: usize) -> &mut String {
        match extra {
            Extra::Linear { p, n, .. } if pin < 2 => {
                if pin == 0 {
                    p
                } else {
                    n
                }
            }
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
            Extra::Resistor(_, pins, _)
            | Extra::CurrentSwitch { pins, .. }
            | Extra::FileSource { pins, .. } => &mut pins[pin],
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
    // The split terminal is only a probe contact. Keep the deck shunts at p.
    builder.exclude_from_shunts(n);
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
    let devices = terminals(&deck)?;
    let mut measured = Vec::new();
    let mut skipped = Vec::new();
    let cuts = find_cuts(&deck, &devices, &c, &bias, &mut skipped)?;
    // Typed laws participate in the bias and Tian solves, but their ports
    // have no editable control pins in the automatic probe graph.
    for (_, path) in &deck.typed {
        let file = path.to_string_lossy();
        let name = flags.get("--top").map_or(file.as_ref(), String::as_str);
        skipped.push(format!(
            r#"{{"device":{},"file":{},"reason":"automatic probing of typed Verilog-AMS controls is unsupported"}}"#,
            quoted(name),
            quoted(&file)
        ));
    }
    for (id, cut) in cuts.iter().enumerate() {
        let e = &devices[cut.device];
        let pin = match (e.kind, cut.pin) {
            ('m' | 'n', _) if cut.kind == 'n' => "control",
            ('m' | 'n', 3) => "bulk",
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
