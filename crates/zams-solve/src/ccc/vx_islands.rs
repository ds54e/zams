//! Static CMOS proofs and transactional VX demotion. Work on a separate
//! worklist so built-in MOS1 devices can follow the native arena ordinals
//! without changing the existing OSDI plan or its fingerprint.
use super::super::{grounded_rail, BoundaryVetoReason};
use super::multirate::{balanced, Checkpoint};
use super::{Bsim, CccPlan, Channels, Circuit, Components, Node, PartitionId, Pins, GROUND};
use crate::{error, MosType, ReducedPreset, Result};
use std::collections::BTreeMap;

fn planar_kind(
    model: &str,
    numeric: &[(String, u64)],
    instance: &[(String, f64)],
) -> Option<MosType> {
    // The tight private-row layout required for Schur5 is irrelevant to
    // external switch connectivity. Require explicit polarity on BSIM cards.
    Bsim::from_card(&model.to_ascii_lowercase(), &[])?;
    let parameter = |key: &str| {
        instance
            .iter()
            .rev()
            .find(|(k, _)| k.eq_ignore_ascii_case(key))
            .map(|(_, v)| *v)
            .or_else(|| {
                numeric
                    .iter()
                    .rev()
                    .find(|(k, _)| k.eq_ignore_ascii_case(key))
                    .map(|(_, v)| f64::from_bits(*v))
            })
    };
    if !matches!(parameter("rbodymod"), None | Some(0. | 1.)) {
        return None;
    }
    match parameter("type")? {
        1. => Some(MosType::Nmos),
        -1. => Some(MosType::Pmos),
        _ => None,
    }
}

#[derive(Clone, Copy, Default)]
struct Feedback {
    any: bool,
    through_logic: bool,
}

// Iterative Kosaraju over the assembled rows, including unowned return paths.
fn feedback(upstream: &[Vec<Node>], gates: &[Gate], ideal_input: &[bool]) -> Vec<Feedback> {
    let n = upstream.len();
    if gates.is_empty() {
        return vec![Feedback::default(); n];
    }
    // A prescribed input can supply charge to several loads without their
    // return currents changing its voltage. Keep the full strobe graph.
    let inputs = |row: usize| -> &[Node] {
        if ideal_input[row] {
            &[]
        } else {
            &upstream[row]
        }
    };
    let mut downstream = vec![vec![]; n];
    for row in 0..n {
        for input in inputs(row) {
            downstream[input.0].push(row);
        }
    }
    let mut seen = vec![false; n];
    let mut order = Vec::with_capacity(n);
    let mut stack = Vec::new();
    for start in 0..n {
        if seen[start] {
            continue;
        }
        stack.push((start, false));
        while let Some((v, done)) = stack.pop() {
            if done {
                order.push(v);
            } else if !std::mem::replace(&mut seen[v], true) {
                stack.push((v, true));
                stack.extend(inputs(v).iter().map(|w| (w.0, false)));
            }
        }
    }
    let mut component = vec![0; n];
    while let Some(start) = order.pop() {
        if !seen[start] {
            continue;
        }
        stack.push((start, false));
        while let Some((v, _)) = stack.pop() {
            if !std::mem::take(&mut seen[v]) {
                continue;
            }
            component[v] = start;
            stack.extend(downstream[v].iter().map(|&w| (w, false)));
        }
    }
    // An analog gate and its channel alone already form an SCC. Protect
    // its rows from cuts, but extend the analog halo upstream only when
    // the loop traverses a proven logic control (including a self-drive).
    let mut cyclic = vec![Feedback::default(); n];
    for gate in gates {
        if let Some(head) = gate.rows.first() {
            let id = component[head.0];
            if gate.inputs.iter().any(|g| component.get(g.0) == Some(&id)) {
                cyclic[id].any = true;
                cyclic[id].through_logic |= gate.vdd.is_some();
            }
        }
    }
    component.into_iter().map(|id| cyclic[id]).collect()
}

#[derive(Default)]
struct Gate {
    rows: Vec<Node>,
    inputs: Vec<Node>,
    vdd: Option<Node>,
    // Only a canonical series stack may have an undriven diffusion.
    stack_output: Option<Node>,
    // A local switch proof licenses only in-place BSIM4 prediction.
    // The full SCC and the electrical cut use vdd independently.
    local_rail: Option<Node>,
}

impl Gate {
    // After checking the two polarities for every input, 2n switches
    // implies exactly one of each. Require n direct pulls on one side,
    // and a simple path using every switch on the other. The arbitrary
    // D/S orientation of extracted fingers must not change this proof.
    fn series_output(&self, switches: &[(usize, usize, usize, bool)]) -> Option<usize> {
        let n = self.inputs.len();
        if !(2..=3).contains(&n) || switches.len() != 2 * n || self.rows.len() != n {
            return None;
        }
        for parallel in [false, true] {
            let mut direct = switches
                .iter()
                .filter(|s| s.3 == parallel)
                .map(|&(a, b, ..)| (a.min(b), a.max(b)));
            let Some((0, output)) = direct.next() else {
                continue;
            };
            if direct.any(|pair| pair != (0, output)) {
                continue;
            }
            let mut path: Vec<_> = switches
                .iter()
                .filter(|s| s.3 != parallel)
                .map(|&(a, b, ..)| (a, b))
                .collect();
            let mut row = output;
            while row != 0 {
                let Some(i) = path.iter().position(|&(a, b)| row == a || row == b) else {
                    break;
                };
                let (a, b) = path.swap_remove(i);
                row = if a == row { b } else { a };
            }
            if row == 0 && path.is_empty() {
                return Some(output);
            }
        }
        None
    }

    // Prove the two networks independently for every vector. Only the
    // inaccessible midpoint of a verified NAND/NOR can float. Its voltage
    // and charge remain unknowns of the transistor solver.
    fn prove(
        &mut self,
        devices: &[u32],
        pins: &[Pins],
        kinds: &[Option<MosType>],
        rails: &[Option<f64>],
    ) -> Option<Node> {
        if self.rows.is_empty()
            || self.inputs.is_empty()
            || self.inputs.len() > 12
            || devices.len() > 128
        {
            return None;
        }
        let vdd = devices
            .iter()
            .find_map(|&i| match (&pins[i as usize], kinds[i as usize]) {
                (Pins::Mos([_, _, _, b, ..]), Some(MosType::Pmos)) => Some(*b),
                _ => None,
            })?;
        let supply = rails.get(vdd.0).copied().flatten()?;
        if !supply.is_finite() || supply <= 0. {
            return None;
        }
        let mut switches = Vec::with_capacity(devices.len());
        let polarities = &mut [0u8; 12][..self.inputs.len()];
        for &i in devices {
            let Pins::Mos([d, g, s, b, GROUND, GROUND]) = pins[i as usize] else {
                return None;
            };
            let pull_up = kinds[i as usize]? == MosType::Pmos;
            let rail = if pull_up { vdd } else { GROUND };
            if b != rail
                || d == s
                || (g != GROUND && rails[g.0].is_some_and(|v| v != 0. && v != supply))
            {
                return None;
            }
            let local = |pin| {
                if pin == rail {
                    Some(0)
                } else {
                    self.rows.binary_search(&pin).ok().map(|i| i + 1)
                }
            };
            let input = self.inputs.binary_search(&g).ok()?;
            polarities[input] |= if pull_up { 2 } else { 1 };
            switches.push((local(d)?, local(s)?, input, pull_up));
        }
        if polarities.iter().any(|&p| p != 3) {
            return None;
        }
        // With one signal row, distinct local endpoints can only be
        // that row and the appropriate rail. Both polarities are present.
        if self.rows.len() == 1 && self.inputs.len() == 1 {
            return Some(vdd);
        }
        let stack = self.series_output(&switches);
        let n = self.rows.len() + 1;
        let mut up = Components::new(n);
        let mut down = Components::new(n);
        let mut levels = vec![0u8; n];
        for bits in 0..1usize << self.inputs.len() {
            up.reset(n);
            down.reset(n);
            for &(a, b, input, p) in &switches {
                if (bits & (1 << input) == 0) == p {
                    if p {
                        up.join(a, b)
                    } else {
                        down.join(a, b)
                    }
                }
            }
            for (i, level) in levels.iter_mut().enumerate().skip(1) {
                let high = up.root(i) == up.root(0);
                let low = down.root(i) == down.root(0);
                if !high && !low && stack.is_some_and(|output| output != i) {
                    continue;
                }
                if high == low {
                    return None;
                }
                *level |= if high { 2 } else { 1 };
            }
        }
        if let Some(output) = stack {
            self.stack_output = Some(self.rows[output - 1]);
            (levels[output] == 3).then_some(vdd)
        } else {
            levels[1..].iter().all(|&l| l == 3).then_some(vdd)
        }
    }

    fn output(&self) -> Option<Node> {
        self.stack_output.or(match self.rows.as_slice() {
            &[r] => Some(r),
            _ => None,
        })
    }
}

pub(super) struct Topology {
    pub(super) plan: CccPlan,
    pub(super) owner: Vec<Option<PartitionId>>,
    pub(super) can_cut: Vec<bool>,
    pub(super) floating_passive: bool,
    gates: Vec<Gate>,
    rails: Vec<Option<f64>>,
    external: Vec<bool>,
    coupled_load: Vec<bool>,
    weak_pairs: usize,
    upstream: Vec<Vec<Node>>,
}

// Sum all explicit plates on a row, including parallel PEX fragments.
// This is an admission ceiling, never a request to lump or drop a stamp.
const MAX_LOAD: f64 = 100e-15;

// A worst-case step on every admitted aggressor injects at most
// VDD * sum(Cc). Count only explicit shunts to fixed rails and those
// plates themselves in the denominator. Never borrow load from another
// signal or from an estimated MOS capacitance.
fn weak_load(mutual: f64, shunt: f64) -> bool {
    mutual > 0. && mutual < 5e-15 && mutual < 0.15 * (shunt + mutual)
}

fn link(graph: &mut [Vec<Node>], a: Node, b: Node) {
    if a != b {
        graph[a.0].push(b);
        graph[b.0].push(a);
    }
}

impl Topology {
    pub(super) fn new(c: &Circuit) -> Result<Self> {
        Self::build(c, None)
    }

    fn build(c: &Circuit, vx_rail: Option<Node>) -> Result<Self> {
        let core = &c.core;
        let n = core.init.len();
        let mut rails = vec![None; n];
        // A time-varying input is still a signal. Only treat it as a
        // prescribed voltage if it passes every other DC boundary check.
        let mut ideal_input = vec![false; n];
        for rail in c.dc_boundaries(&[], |veto| {
            if veto.reasons == [BoundaryVetoReason::TimeDependentSource] {
                if let Some((pin, _)) = grounded_rail(veto.positive, veto.negative) {
                    ideal_input[pin.0] = true;
                }
            }
        })? {
            rails[rail.rail.0] = Some(rail.voltage);
        }
        let signal = |node: Node| node != GROUND && rails[node.0].is_none();
        let devices = core.recipes.len() + core.mos1_group.len();
        let mut pins = Vec::with_capacity(devices);
        let mut kinds = Vec::with_capacity(devices);
        for (recipe, _) in core.recipes.iter() {
            let terminals = recipe.ccc_pins();
            let kind = if recipe.terminals.len() == 4 {
                planar_kind(&recipe.model, &recipe.inputs.numeric, &recipe.instance)
            } else {
                None
            };
            pins.push(terminals);
            kinds.push(kind);
        }
        for (_, m) in &core.mos1_group {
            let [d, g, s, b] = m.terminals;
            pins.push(Pins::Mos([d, g, s, b, GROUND, GROUND]));
            kinds.push((m.vth > 0. && m.kp > 0.).then_some(m.kind));
        }
        let cut: Vec<_> = rails.iter().map(Option::is_some).collect();
        let plan = Channels::connect(&cut, &pins, 0..pins.len()).pack(&pins, &core.capacitors)?;
        let mut gates = Vec::with_capacity(plan.partitions().len());
        let mut owner = vec![None; n];
        let mut upstream = vec![vec![]; n];
        let mut tapped = vec![false; n];
        for device in &pins {
            if let Pins::Mos([_, g, _, b, t, sub]) = *device {
                for r in [g, b, t, sub].into_iter().filter(|&r| signal(r)) {
                    tapped[r.0] = true;
                }
            }
        }
        for p in plan.partitions() {
            let mut gate = Gate::default();
            for &i in plan.devices(p.id()) {
                if let Pins::Mos([d, g, s, ..]) = pins[i as usize] {
                    for row in [d, s].into_iter().filter(|&x| signal(x)) {
                        gate.rows.push(row);
                        owner[row.0] = Some(p.id());
                        // Retain direct channel returns even on driven pins.
                        ideal_input[row.0] = false;
                    }
                    gate.inputs.push(g);
                }
            }
            for group in [&mut gate.rows, &mut gate.inputs] {
                group.sort_unstable();
                group.dedup();
            }
            gate.vdd = gate.prove(plan.devices(p.id()), &pins, &kinds, &rails);
            if let Some(output) = gate.stack_output {
                if gate.rows.iter().any(|&r| r != output && tapped[r.0]) {
                    gate.vdd = None;
                }
            }
            gates.push(gate);
        }

        // A logic cone may start at an analog interface. Topologically
        // order the static outputs alone, leaving latch/ring cycles and
        // their dependants unmarked. Keep two distinct facts: an unbroken
        // path to prescribed sources, and the weaker local condition that
        // each immediate input has a proven driver. The latter is enough
        // to try a checked tangent while keeping all terminals in Newton.
        let mut remaining = vec![0; gates.len()];
        let mut consumers = vec![vec![]; n];
        let mut queue = Vec::new();
        let mut rooted = vec![true; gates.len()];
        let mut local = vec![true; gates.len()];
        for (i, gate) in gates.iter().enumerate() {
            if gate.vdd.is_none() || gate.output().is_none() {
                rooted[i] = false;
                continue;
            }
            for &g in gate
                .inputs
                .iter()
                .filter(|&&g| signal(g) && !ideal_input[g.0])
            {
                if owner[g.0].is_some_and(|id| {
                    let driver = &gates[id.index()];
                    driver.vdd == gate.vdd && driver.output() == Some(g)
                }) {
                    consumers[g.0].push(i);
                    remaining[i] += 1;
                } else {
                    rooted[i] = false;
                    local[i] = false;
                }
            }
            if remaining[i] == 0 {
                queue.push(i);
            }
        }
        while let Some(i) = queue.pop() {
            let out = gates[i].output().unwrap();
            if local[i] {
                gates[i].local_rail = gates[i].vdd;
            }
            for &j in &consumers[out.0] {
                rooted[j] &= rooted[i];
                remaining[j] -= 1;
                if remaining[j] == 0 {
                    queue.push(j);
                }
            }
        }
        for (p, gate) in plan.partitions().iter().zip(&mut gates) {
            let i = p.id().index();
            rooted[i] &= remaining[i] == 0;
            if gate.stack_output.is_some() && !rooted[i] {
                gate.vdd = None;
            }
            if let (Some(&head), Some(_)) = (gate.rows.first(), gate.vdd) {
                // Only proven static gates have one-way control edges.
                for &row in &gate.rows {
                    link(&mut upstream, head, row);
                }
                upstream[head.0].extend(gate.inputs.iter().copied().filter(|&g| signal(g)));
            } else {
                for &i in plan.devices(p.id()) {
                    let Pins::Mos([d, g, s, b, t, sub]) = pins[i as usize] else {
                        continue;
                    };
                    // Any pair of signal pins can exchange charge. Cgb couples
                    // gate and bulk even when both channel pins are on rails.
                    for (x, y) in [(d, s), (d, g), (d, b), (s, g), (s, b), (g, b)] {
                        if signal(x) && signal(y) {
                            link(&mut upstream, x, y);
                        }
                    }
                    if let Some(&head) = gate.rows.first() {
                        upstream[head.0].extend([t, sub].into_iter().filter(|&r| signal(r)));
                    }
                }
            }
        }

        let mut dc = Components::new(n + 1);
        let dc_row = |r: Node| if signal(r) { r.0 } else { n };
        for &(p, q, r) in &core.resistors {
            if r > 0. && r.is_finite() {
                dc.join(dc_row(p), dc_row(q));
            }
        }
        let mut load = vec![0.; n];
        let mut shunt_load = vec![0.; n];
        let mut pairs = BTreeMap::new();
        let mut coupled_load = vec![true; n];
        for &(a, b, value) in &core.capacitors {
            for (r, other) in [(a, b), (b, a)] {
                if !signal(r) {
                    continue;
                }
                load[r.0] += if value > 0. && a != b {
                    value
                } else {
                    f64::INFINITY
                };
                if !signal(other) {
                    shunt_load[r.0] += value;
                    coupled_load[r.0] &= other == GROUND
                        || owner[r.0].is_some_and(|id| gates[id.index()].local_rail == Some(other));
                }
            }
            if signal(a) && signal(b) {
                *pairs.entry((a.min(b), a.max(b))).or_insert(0.) += value;
            }
        }
        for (ok, total) in coupled_load.iter_mut().zip(load.iter()) {
            *ok &= *total <= MAX_LOAD;
        }
        let mut external = vec![false; n];
        let mut hazard = vec![false; n];
        // visit_connections emits capacitors, devices, then layouts in
        // assembly order. Match their known subsequence once, consuming
        // one occurrence per stamp. Extra identical loads stay external.
        let mut caps = core.capacitors.iter().peekable();
        let mut mos = core
            .mos1_group
            .iter()
            .map(|(i, _)| core.devices[*i].0.nodes())
            .peekable();
        let mut native = core
            .layouts
            .iter()
            .enumerate()
            .filter(|&(i, _)| kinds[i].is_some() && matches!(pins[i], Pins::Mos(_)))
            .map(|(_, layout)| layout.rows())
            .peekable();
        c.visit_connections(|stamp, rows| {
            use super::super::Stamp;
            let capacitor = matches!((stamp,rows), (Stamp::Capacitor,[a,b])
                if caps.next_if(|&&(p,q,_)| (p,q) == (*a,*b)).is_some());
            // Defer both directions until every other stamp has been
            // checked. In particular a parallel resistor must win even
            // when it follows the plate in the input.
            if capacitor && signal(rows[0]) && signal(rows[1]) {
                // No internal diffusion may become a crossing port.
                for &r in rows {
                    if owner[r.0].is_none_or(|id| gates[id.index()].output() != Some(r)) {
                        external[r.0] = true;
                        coupled_load[r.0] = false;
                    }
                }
                return;
            }
            let supported_cut = match (stamp, rows) {
                _ if capacitor => true,
                (Stamp::Device(_), _) if mos.next_if_eq(&rows).is_some() => return,
                (Stamp::Native(_), _)
                    if mos.peek().is_none()
                        && native
                            .next_if(|pins| pins.iter().copied().eq(rows.iter().map(|r| r.0)))
                            .is_some() =>
                {
                    return
                }
                (Stamp::Linear(i), [a, b, p, q]) => {
                    if core.numerical_shunts.contains(&i) {
                        return;
                    }
                    // A VCCS sensing a proven gate and driving a passive
                    // receiver has no S/D path back into the clock.
                    ((a, b) == (p, q) && core.linear_branches[i].4 > 0.)
                        || (*q == GROUND
                            && owner
                                .get(p.0)
                                .copied()
                                .flatten()
                                .is_some_and(|id| gates[id.index()].vdd.is_some())
                            && [a, b].iter().all(|r| {
                                **r == GROUND || (!core.current_rows[r.0] && owner[r.0].is_none())
                            }))
                }
                _ => false,
            };
            // Unknown pin directions couple all signal terminals. Use a
            // non-prescribed hub so stopping at a driven pin during the
            // SCC walk cannot disconnect the other terminals of the stamp.
            let mut hub = None;
            for r in rows.iter().copied().filter(|&x| signal(x)) {
                let rail = owner[r.0].and_then(|id| gates[id.index()].vdd);
                let shunt = capacitor
                    && rail.is_some()
                    && load[r.0] <= MAX_LOAD
                    && rows
                        .iter()
                        .all(|&x| x == r || x == GROUND || Some(x) == rail);
                external[r.0] |= !shunt;
                coupled_load[r.0] &= capacitor;
                hazard[r.0] |= !supported_cut;
                if let Some(pin) = hub {
                    link(&mut upstream, pin, r);
                }
                if hub.is_none_or(|pin| ideal_input[pin.0]) {
                    hub = Some(r);
                }
            }
        });
        if caps.next().is_some() || mos.next().is_some() || native.next().is_some() {
            return Err(error("incomplete CCC device connectivity"));
        }
        for &node in &core.ic_nodes {
            if node != GROUND {
                external[node.0] = true;
                coupled_load[node.0] = false;
            }
        }
        // A non-channel tap on a stack midpoint invalidates the directional
        // proof as well as the cut. Restore all reverse paths before SCCs.
        for gate in &mut gates {
            if let Some(output) = gate.stack_output {
                if gate.rows.iter().any(|&r| r != output && external[r.0]) {
                    for &g in gate.inputs.iter().filter(|&&g| signal(g)) {
                        link(&mut upstream, output, g);
                    }
                    gate.vdd = None;
                    gate.local_rail = None;
                }
            }
        }
        // Only VX on its requested rail gets the exception. Require the
        // entire logic path to be rooted at prescribed inputs for an SCC
        // change, even for gates eligible for coupled prediction.
        for &(driver, _) in plan.bulk_edges() {
            rooted[driver.index()] = false;
        }
        let mut strong = vec![None; gates.len()];
        // Coalesce parallel fragments before admission. Spend the bounded
        // charge budget on the smallest pairs first, breaking ties by row.
        // All other crossings (including high-Z or analog endpoints) stay
        // bidirectional, regardless of their capacitance.
        let mut pairs: Vec<_> = pairs.into_iter().collect();
        pairs.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut admitted = vec![0.; n];
        let mut weak = Vec::new();
        for ((a, b), value) in pairs {
            let mut driver = |r: Node| {
                let rail = vx_rail?;
                let id = owner[r.0]?;
                let gate = &gates[id.index()];
                if !rooted[id.index()]
                    || gate.vdd != Some(rail)
                    || gate.output() != Some(r)
                    || !coupled_load[r.0]
                    || !weak_load(admitted[r.0] + value, shunt_load[r.0])
                {
                    return None;
                }
                let nominal = rails[rail.0]?;
                strong[id.index()]
                    .get_or_insert_with(|| {
                        super::vx_driver::strong_pulls(c, plan.devices(id), nominal)
                    })
                    .then_some(rail)
            };
            if a != b && value > 0. && driver(a).is_some_and(|rail| driver(b) == Some(rail)) {
                admitted[a.0] += value;
                admitted[b.0] += value;
                weak.push((a, b));
            } else {
                external[a.0] = true;
                external[b.0] = true;
                link(&mut upstream, a, b);
            }
        }
        let weak_pairs = weak.len();
        // A passive cut needs a physical resistive path to a fixed rail.
        let cyclic = feedback(&upstream, &gates, &ideal_input);
        // A scheduling exception never removes a physical plate or a
        // strobe dependency. The solver retains both charge equations.
        for (a, b) in weak {
            link(&mut upstream, a, b);
        }
        let mut can_cut: Vec<_> = (0..n)
            .map(|i| {
                signal(Node(i))
                    && !core.current_rows[i]
                    && !cyclic[i].any
                    && !hazard[i]
                    && (owner[i].is_some() || dc.root(i) == dc.root(n))
            })
            .collect();
        for gate in &mut gates {
            // A proven pull-up/pull-down drives hidden resistive loads even
            // if feedback disqualifies the gate. A pass channel may be open.
            if gate.vdd.is_some() {
                for &r in &gate.rows {
                    if gate.stack_output.is_none_or(|out| out == r) {
                        dc.join(r.0, n);
                    } else {
                        can_cut[r.0] = false;
                    }
                }
            }
            if gate.rows.first().is_some_and(|r| cyclic[r.0].through_logic) {
                gate.vdd = None;
            }
            if gate.vdd.is_none() {
                for &r in gate.rows.iter().chain(&gate.inputs).filter(|&&r| signal(r)) {
                    can_cut[r.0] = false;
                }
            }
        }
        // Check the original R/C terminals, including private rows. Voltage
        // laws can reference hidden nodes. Capacitors and numerical shunts cannot.
        for law in core.kvl.iter().filter(|law| law.control_term.is_none()) {
            let (_, _, p, q, _) = core.linear_branches[law.voltage_term];
            dc.join(dc_row(p), dc_row(q));
        }
        let reference = dc.root(n);
        let floating_passive = core
            .resistors
            .iter()
            .chain(&core.capacitors)
            .any(|&(a, b, _)| {
                [a, b].into_iter().any(|r| {
                    signal(r)
                        && !core.current_rows[r.0]
                        && owner[r.0].is_none()
                        && dc.root(r.0) != reference
                })
            });
        Ok(Self {
            plan,
            owner,
            can_cut,
            floating_passive,
            gates,
            rails,
            external,
            coupled_load,
            weak_pairs,
            upstream,
        })
    }
}

/// Device ordinals are native arenas followed by MOS1 channels in insertion order.
pub struct Islands {
    topology: Topology,
    digital: Vec<PartitionId>,
    native: Vec<PartitionId>,
    vdd: Node,
    nominal: f64,
}

impl Circuit {
    /// Include every resolved .meas and .probe row in `observed`. The
    /// assembled circuit already records .ic. Require a known, fixed VDD.
    pub fn vx_islands(&self, preset: &str, vdd: Node, observed: &[Node]) -> Result<Islands> {
        if preset != "vx" || matches!(self.reduced_preset, Some(ReducedPreset::Ax)) {
            return Err(error("digital islands require vx"));
        }
        let mut topology = Topology::build(self, Some(vdd))?;
        let nominal = topology
            .rails
            .get(vdd.0)
            .copied()
            .flatten()
            .filter(|v| v.is_finite() && *v > 0.)
            .ok_or_else(|| error("expected fixed positive VX rail"))?;
        for &node in observed.iter().filter(|&&r| r != GROUND) {
            *topology
                .external
                .get_mut(node.0)
                .ok_or_else(|| error("unknown observed VX row"))? = true;
            topology.coupled_load[node.0] = false;
        }
        let mut allowed = Vec::new();
        let mut in_place = Vec::new();
        for (p, gate) in topology.plan.partitions().iter().zip(&topology.gates) {
            let mut eligible = p.eligible()
                && gate.vdd == Some(vdd)
                && gate.rows.iter().all(|r| !topology.external[r.0]);
            let mut coupled = p.eligible()
                && gate.local_rail == Some(vdd)
                && gate.rows.iter().all(|r| topology.coupled_load[r.0]);
            for &i in topology.plan.devices(p.id()) {
                if let Some(layout) = self.core.layouts.get(i as usize) {
                    let private = !layout.internal_rows().any(|r| topology.external[r]);
                    eligible &= private;
                    coupled &= private;
                } else {
                    coupled = false;
                }
            }
            allowed.push(eligible);
            in_place.push(coupled);
        }
        // A proven output with a direct probe or analog stamp is already
        // the halo. For gate-only loads retain the last driver before the
        // unproved transistor network. Never propagate the veto recursively.
        for &(driver, load) in topology.plan.gate_edges() {
            if topology.gates[load.index()].vdd != Some(vdd) {
                allowed[driver.index()] = false;
            }
        }
        for &(driver, _) in topology.plan.bulk_edges() {
            allowed[driver.index()] = false;
            in_place[driver.index()] = false;
        }
        let native = topology
            .plan
            .partitions()
            .iter()
            .filter(|p| in_place[p.id().index()])
            .map(|p| p.id())
            .collect();
        let digital = topology
            .plan
            .partitions()
            .iter()
            .filter(|p| allowed[p.id().index()])
            .map(|p| p.id())
            .collect();
        Ok(Islands {
            topology,
            digital,
            native,
            vdd,
            nominal,
        })
    }
}

impl Islands {
    pub fn plan(&self) -> &CccPlan {
        &self.topology.plan
    }
    /// Number of signal pairs omitted only from the feedback walk.
    pub fn weak_pairs(&self) -> usize {
        self.topology.weak_pairs
    }
    pub fn digital(&self) -> &[PartitionId] {
        &self.digital
    }
    /// Rail-driven logic with bounded interstage loading. These gates
    /// remain in the coupled system, including every feedback edge.
    pub fn native(&self) -> &[PartitionId] {
        &self.native
    }

    pub(super) fn ports(&self, id: PartitionId) -> Option<(&[Node], Node)> {
        let gate = &self.topology.gates[id.index()];
        Some((&gate.inputs, gate.output()?))
    }

    pub(super) fn topology(&self) -> &Topology {
        &self.topology
    }
    pub fn is_digital(&self, node: Node) -> bool {
        self.topology
            .owner
            .get(node.0)
            .copied()
            .flatten()
            .is_some_and(|id| self.digital.binary_search(&id).is_ok())
    }
}

#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
pub struct Demotions {
    pub dwell: u64,
    pub rail: u64,
    pub charge: u64,
    pub strobe: u64,
    pub invalid: u64,
    pub retries: u64,
}

const DWELL: u8 = 1;
const RAIL: u8 = 2;
const CHARGE: u8 = 4;
const STROBE: u8 = 8;
const INVALID: u8 = 16;

impl Demotions {
    fn record(&mut self, reasons: u8) {
        self.dwell += u64::from(reasons & DWELL != 0);
        self.rail += u64::from(reasons & RAIL != 0);
        self.charge += u64::from(reasons & CHARGE != 0);
        self.strobe += u64::from(reasons & STROBE != 0);
        self.invalid += u64::from(reasons & INVALID != 0);
        self.retries += 1;
    }
}

struct Strobe {
    start: f64,
    end: f64,
    cone: Vec<usize>,
}

pub struct Monitor<'a> {
    islands: &'a Islands,
    thresholds: [f64; 2],
    tau: f64,
    delta: f64,
    quiet_steps: usize,
    remaining: Vec<usize>,
    inputs: Vec<Node>,
    consumers: Vec<Vec<usize>>,
    dwell: Vec<f64>,
    last_time: Option<f64>,
    strobes: Vec<Strobe>,
    counts: Demotions,
    scratch: WindowScratch,
}

#[derive(Default)]
struct WindowScratch {
    active: Vec<PartitionId>,
    demoted: Vec<bool>,
    samples: Vec<(f64, f64)>,
    volts: Vec<f64>,
    evaluation: Evaluation,
}

/// Piecewise linear voltages, including both endpoints and all internal
/// breakpoints. Retain the selected inputs and supply only.
pub struct Trace<'a> {
    inputs: &'a [Node],
    vdd: Node,
    samples: &'a mut Vec<(f64, f64)>,
    volts: &'a mut Vec<f64>,
    invalid: bool,
    charge_passed: Option<bool>,
}

impl Trace<'_> {
    pub fn observe(&mut self, time: f64, volts: &[f64]) -> Result<()> {
        if !time.is_finite() || self.samples.last().is_some_and(|s| time <= s.0) {
            return Err(error("invalid VX sample time"));
        }
        let mut voltage = |node: &Node| {
            volts
                .get(node.0)
                .copied()
                .filter(|v| v.is_finite())
                .ok_or_else(|| {
                    self.invalid = true;
                    error("invalid VX voltage")
                })
        };
        let rail = voltage(&self.vdd)?;
        for node in self.inputs {
            self.volts.push(voltage(node)?);
        }
        self.samples.push((time, rail));
        Ok(())
    }

    /// Check every charge ledger submitted for this window. A later clean
    /// sample cannot erase an earlier violation.
    pub fn balance(&mut self, residual: f64, transferred: f64) {
        self.charge_passed =
            Some(self.charge_passed.unwrap_or(true) && balanced(residual, transferred));
    }
}

impl Islands {
    pub fn monitor(
        &self,
        thresholds: [f64; 2],
        tau: f64,
        delta: f64,
        quiet_steps: usize,
    ) -> Result<Monitor<'_>> {
        let [lo, hi] = thresholds;
        if !(0. <= lo && lo < hi && hi <= self.nominal)
            || !tau.is_finite()
            || !delta.is_finite()
            || tau < 0.
            || delta < 0.
            || quiet_steps == 0
        {
            return Err(error("invalid VX monitor thresholds"));
        }
        let mut consumers = BTreeMap::<Node, Vec<usize>>::new();
        for (i, id) in self.digital.iter().enumerate() {
            for &node in &self.topology.gates[id.index()].inputs {
                if node == GROUND {
                    continue;
                }
                consumers.entry(node).or_default().push(i);
            }
        }
        let (inputs, consumers): (Vec<_>, Vec<_>) = consumers.into_iter().unzip();
        Ok(Monitor {
            islands: self,
            thresholds,
            tau,
            delta,
            quiet_steps,
            remaining: vec![0; self.digital.len()],
            dwell: vec![0.; inputs.len()],
            inputs,
            consumers,
            last_time: None,
            strobes: vec![],
            counts: Demotions::default(),
            scratch: WindowScratch::default(),
        })
    }
}

#[derive(Default)]
struct Evaluation {
    reasons: Vec<u8>,
    busy: Vec<bool>,
    dwell: Vec<f64>,
}

impl Monitor<'_> {
    /// Each cause is counted once per rejected trial, even for simultaneous
    /// triggers on many members of a cone.
    pub fn counts(&self) -> Demotions {
        self.counts
    }

    pub fn active(&self) -> Vec<PartitionId> {
        self.active_ids().collect()
    }

    fn active_ids(&self) -> impl Iterator<Item = PartitionId> + '_ {
        self.islands
            .digital
            .iter()
            .zip(&self.remaining)
            .filter_map(|(&id, &n)| (n == 0).then_some(id))
    }

    /// The guard interval may start at the last committed time, never earlier.
    pub fn add_strobe(&mut self, decision: Node, time: f64, guard: f64, hold: f64) -> Result<()> {
        let t = &self.islands.topology;
        let start = time - guard;
        let end = time + hold;
        if !start.is_finite()
            || !end.is_finite()
            || guard < 0.
            || hold < 0.
            || self.last_time.is_some_and(|last| start < last)
            || decision.0 >= t.owner.len()
        {
            return Err(error("invalid VX decision window"));
        }
        let mut stack = vec![decision];
        let mut visited = vec![false; t.owner.len()];
        let mut cone = Vec::new();
        while let Some(node) = stack.pop() {
            if std::mem::replace(&mut visited[node.0], true) {
                continue;
            }
            if let Some(id) = t.owner[node.0] {
                if let Ok(i) = self.islands.digital.binary_search(&id) {
                    cone.push(i);
                }
            }
            stack.extend_from_slice(&t.upstream[node.0]);
        }
        cone.sort_unstable();
        cone.dedup();
        self.strobes.push(Strobe { start, end, cone });
        Ok(())
    }

    fn evaluate(&self, start: f64, end: f64, trace: Trace<'_>, out: &mut Evaluation) -> Result<()> {
        if trace.invalid
            || trace.samples.first().map(|s| s.0) != Some(start)
            || trace.samples.last().map(|s| s.0) != Some(end)
            || trace.charge_passed.is_none()
        {
            return Err(error("incomplete VX step trace"));
        }
        let mut global = 0;
        if trace.charge_passed == Some(false) {
            global |= CHARGE;
        }
        if trace
            .samples
            .iter()
            .any(|s| (s.1 - self.islands.nominal).abs() > self.delta)
        {
            global |= RAIL;
        }
        let Evaluation {
            reasons,
            busy,
            dwell,
        } = out;
        reasons.clear();
        reasons.resize(self.remaining.len(), global);
        busy.clear();
        busy.resize(reasons.len(), false);
        for strobe in &self.strobes {
            if start <= strobe.end && end >= strobe.start {
                for &i in &strobe.cone {
                    reasons[i] |= STROBE;
                }
            }
        }
        let [lo, hi] = self.thresholds;
        let inside = |x| lo < x && x < hi;
        dwell.clone_from(&self.dwell);
        let width = dwell.len();
        for (k, pair) in trace.samples.windows(2).enumerate() {
            let dt = pair[1].0 - pair[0].0;
            for (j, duration) in dwell.iter_mut().enumerate() {
                let i = k * width + j;
                let (a, b) = (trace.volts[i], trace.volts[i + width]);
                if !inside(a) {
                    *duration = 0.;
                }
                // Intersect the actual linear segment with the open input
                // band. This catches a complete crossing between samples.
                let fraction = if a == b {
                    if inside(a) {
                        1.
                    } else {
                        0.
                    }
                } else {
                    if !(a - b).is_finite() {
                        return Err(error("VX input range overflow"));
                    }
                    ((a.max(b).min(hi) - a.min(b).max(lo)).max(0.) / (a - b).abs()).min(1.)
                };
                *duration += dt * fraction;
                for &i in &self.consumers[j] {
                    busy[i] |= fraction > 0.;
                    if *duration > self.tau {
                        reasons[i] |= DWELL;
                    }
                }
                if !inside(b) {
                    *duration = 0.;
                }
            }
        }
        Ok(())
    }

    /// Solve with the indicated digital IDs. An empty list requires a full
    /// transistor-level step. Inspect a speculative trace before publishing
    /// anything. Only a committed trace advances the dwell and quiet clocks.
    pub fn step<S: Checkpoint>(
        &mut self,
        state: &mut S,
        start: f64,
        end: f64,
        mut solve: impl FnMut(&mut S, &[PartitionId], &mut Trace<'_>) -> Result<()>,
    ) -> Result<bool> {
        if !start.is_finite()
            || !end.is_finite()
            || !(end - start).is_finite()
            || end <= start
            || self.last_time.is_some_and(|t| t != start)
        {
            return Err(error("noncontiguous VX window"));
        }
        let mark = state.save()?;
        // Reuse storage only. Both attempts start with an empty trace
        // and evaluate against the same committed dwell clocks.
        let mut scratch = std::mem::take(&mut self.scratch);
        scratch.active.clear();
        scratch.active.extend(self.active_ids());
        let mut run = |monitor: &Self, state: &mut S, ids: &[PartitionId], eval: &mut _| {
            scratch.samples.clear();
            scratch.volts.clear();
            let mut trace = Trace {
                inputs: &monitor.inputs,
                vdd: monitor.islands.vdd,
                samples: &mut scratch.samples,
                volts: &mut scratch.volts,
                invalid: false,
                charge_passed: None,
            };
            solve(state, ids, &mut trace)?;
            if ids.is_empty() && trace.charge_passed == Some(false) {
                return Err(error("monolithic VX charge imbalance"));
            }
            monitor.evaluate(start, end, trace, eval)
        };
        let mut trial = run(self, state, &scratch.active, &mut scratch.evaluation);
        let demoted = &mut scratch.demoted;
        demoted.clear();
        demoted.resize(self.remaining.len(), false);
        let mut causes = 0;
        if !scratch.active.is_empty() {
            for (i, flag) in demoted.iter_mut().enumerate() {
                let bits = trial
                    .as_ref()
                    .map_or(INVALID, |_| scratch.evaluation.reasons[i]);
                if self.remaining[i] == 0 && bits != 0 {
                    *flag = true;
                    causes |= bits;
                }
            }
        }
        if causes != 0 {
            self.counts.record(causes);
            // A failed monolithic solve must not silently re-promote the
            // partition on the caller's next attempt at the same time.
            for (left, &flag) in self.remaining.iter_mut().zip(demoted.iter()) {
                if flag {
                    *left = self.quiet_steps;
                }
            }
            state.rewind(&mark)?;
            trial = run(self, state, &[], &mut scratch.evaluation);
        }
        let accepted = match trial {
            Ok(()) => &mut scratch.evaluation,
            Err(e) => {
                state.rewind(&mark)?;
                return Err(e);
            }
        };
        for (i, left) in self.remaining.iter_mut().enumerate() {
            if demoted[i] || accepted.reasons[i] != 0 {
                *left = self.quiet_steps;
            } else if *left > 0 {
                if accepted.busy[i] {
                    *left = self.quiet_steps;
                } else {
                    *left -= 1;
                }
            }
        }
        std::mem::swap(&mut self.dwell, &mut accepted.dwell);
        self.scratch = scratch;
        self.last_time = Some(end);
        Ok(causes != 0)
    }
}

#[cfg(test)]
mod tests {
    use super::super::{RECONVERGENT_CMOS, THREE_INVERTERS};
    use super::*;
    use crate::parse_netlist;

    // The NAND midpoint has a PMOS pull-up for b=0. The NOR midpoint
    // has an NMOS pull-down for b=1. These preserve the output functions
    // while ensuring that even both-off series stacks have a DC path.
    const DECK: &str = "
.model nch nmos level=1 vto=0.35
.model pch pmos level=1 vto=-0.35
Vdd vdd 0 1
Va a 0 pulse(0 1 1n 1p 1p 1n 2n)
Vb b 0 pulse(0 1 2n 1p 1p 2n 4n)
M1 inv a vdd vdd pch
M2 inv a 0 0 nch
M3 nand inv vdd vdd pch
M4 nand b vdd vdd pch
M5 nand inv nx 0 nch
M6 nx b 0 0 nch
M7 nx b vdd vdd pch
M8 nor nand 0 0 nch
M9 nor b 0 0 nch
M10 nor nand px vdd pch
M11 px b vdd vdd pch
M12 px b 0 0 nch
M13 halo nor vdd vdd pch
M14 halo nor 0 0 nch
* Pass and transmission gates plus a bootstrapped sampling switch
Ranalog analog 0 1k
Mpass pass halo analog 0 nch
Mtg1 tg a analog 0 nch
Mtg2 tg invb analog vdd pch
Mboot boot a vdd 0 nch
Cboot boot b 1p
Msamp sample boot analog 0 nch
Chold sample 0 1p
* StrongARM differential pair, precharge, tail and regenerative outputs
Mtail tail a 0 0 nch
Mleft l b tail 0 nch
Mright r invb tail 0 nch
Mreset1 qp a vdd vdd pch
Mreset2 qn a vdd vdd pch
Mpl qp qn vdd vdd pch
Mpr qn qp vdd vdd pch
Mnl qp qn l 0 nch
Mnr qn qp r 0 nch
* Two individually valid inverters in a feedback SCC, plus a self-loop
Msp s t vdd vdd pch
Msn s t 0 0 nch
Mtp t s vdd vdd pch
Mtn t s 0 0 nch
Mfp f f vdd vdd pch
Mfn f f 0 0 nch
* CDAC, domino, and an otherwise static output with analog capacitance
C0 plate a 1p
C1 plate b 2p
Mpre dyn a vdd vdd pch
Meval dyn b footer 0 nch
Mfoot footer a 0 0 nch
Mcp loaded b vdd vdd pch
Mcn loaded b 0 0 nch
Cload loaded plate 1p
* Observed nodes and an independent path outside the decision cone
Mpp probed a vdd vdd pch
Mpn probed a 0 0 nch
Mmp measured b vdd vdd pch
Mmn measured b 0 0 nch
Mip seed a vdd vdd pch
Min seed a 0 0 nch
.ic v(seed)=0
Mup other b vdd vdd pch
Mun other b 0 0 nch
";

    fn classify(c: &Circuit) -> Result<Islands> {
        // The CLI resolves .probe v(probed) and .meas ... v(measured)
        // separately from the solver netlist.
        c.vx_islands(
            "vx",
            c.node("vdd").unwrap(),
            &["probed", "measured"].map(|s| c.probe_node(s).unwrap()),
        )
    }

    #[test]
    fn vx_planar_bsim_selectors_require_known_polarity() {
        let model = [
            ("TYPE".into(), (-1f64).to_bits()),
            ("rbodyMod".into(), 1f64.to_bits()),
        ];
        let kind = |instance: &[(String, f64)]| planar_kind("bsim4_ecl", &model, instance);
        assert_eq!(kind(&[]), Some(MosType::Pmos));
        assert_eq!(
            kind(&[("rbodymod".into(), 0.), ("type".into(), 1.)]),
            Some(MosType::Nmos)
        );
        assert_eq!(kind(&[("rbodymod".into(), 2.)]), None);
        assert_eq!(
            planar_kind("bsim4va", &[], &[("type".into(), 1.)]),
            Some(MosType::Nmos)
        );
        assert_eq!(planar_kind("bsim4_ecl", &[], &[]), None);
        assert_eq!(planar_kind("unknown", &model, &[]), None);
    }

    fn assert_analog_ring(feedback: &str) -> Result<()> {
        let c = parse_netlist(&format!("{THREE_INVERTERS}\n{feedback}"))?;
        let islands = c.vx_islands("vx", c.node("vdd").unwrap(), &[])?;
        for name in ["y1", "y2", "y3"] {
            assert!(
                !islands.is_digital(c.node(name).unwrap()),
                "{feedback}: {name}"
            );
        }
        Ok(())
    }

    #[test]
    fn vx_moscap_feedback_keeps_the_entire_inverter_ring_analog() -> Result<()> {
        assert_analog_ring("Mfb y3 a y3 0 n")?;
        // A series resistor lets the gate voltage respond to returned charge.
        assert_analog_ring("Vin clk 0 pulse(0 1 1n 1p 1p 1n 2n)\nRin clk a 1k\nMfb y3 a y3 0 n")
    }

    #[test]
    fn vx_mos_bulk_feedback_keeps_the_entire_inverter_ring_analog() -> Result<()> {
        assert_analog_ring("Mfb y3 vdd y3 a p")?;
        assert_analog_ring("Mfb vdd y3 0 a n")
    }

    #[test]
    fn vx_contested_mos_feedback_keeps_the_entire_inverter_ring_analog() -> Result<()> {
        assert_analog_ring("Mfb y3 a 0 0 n")?;
        assert_analog_ring("Mfb y3 a y2 0 n")
    }

    #[test]
    fn vx_reconvergent_static_cmos_stays_digital() -> Result<()> {
        let c = parse_netlist(RECONVERGENT_CMOS)?;
        let islands = c.vx_islands("vx", c.node("vdd").unwrap(), &[])?;
        for name in ["x", "y1", "y2", "y3", "mid"] {
            assert!(islands.is_digital(c.node(name).unwrap()), "{name}");
        }
        Ok(())
    }

    #[test]
    fn vx_moscap_load_keeps_only_its_driver_analog() -> Result<()> {
        let c = parse_netlist(&format!(
            "{THREE_INVERTERS}\nMload plate y3 plate 0 n\nR1 plate 0 1k"
        ))?;
        let islands = c.vx_islands("vx", c.node("vdd").unwrap(), &[])?;
        let stages = ["y1", "y2", "y3"].map(|name| c.node(name).unwrap());
        assert_eq!(stages.map(|r| islands.is_digital(r)), [true, true, false]);
        assert_eq!(
            stages.map(|r| islands.topology.can_cut[r.0]),
            [true, true, false]
        );
        Ok(())
    }

    #[test]
    fn vx_non_mos_feedback_keeps_the_entire_inverter_ring_analog() -> Result<()> {
        for feedback in [
            "Rfb y3 a 1k",
            "Cfb y3 a 1p",
            "Rfb y3 mid 1k\nCfb mid a 1p",
            ".model sw1 sw(ron=1 roff=1meg vt=0.5)\nSfb y3 a vdd 0 sw1",
            // A prescribed first terminal must not hide the y3 -> a path.
            "Vclk clk 0 pulse(0 1 1n 1p 1p 1n 2n)\n\
             .model sw1 sw(ron=1 roff=1meg vt=0.5)\nSfb clk a y3 0 sw1",
            ".model d1 d\nDfb y3 a d1",
        ] {
            assert_analog_ring(feedback)?;
        }
        Ok(())
    }

    #[test]
    fn vx_crossing_plates_require_two_drivers_and_a_joint_charge_bound() -> Result<()> {
        let driven = "Va a 0 pulse(0 1 1n 1p 1p 1n 2n)";
        for (drive, plates, weak) in [
            (driven, "Cc y1 y3 1f", true),
            // A floating input remains a return path even for a tiny plate.
            ("", "Cfb y3 a 1p", false),
            ("", "Cfb y3 a 0.1f\nCa a 0 20f", false),
            (driven, "Cfb y3 y1 3f", false),
            (driven, "Cfb y3 y1 5f\nCx y1 0 30f\nCy y3 0 30f", false),
            (driven, "Cc y1 y3 1f\nCparallel y3 y1 2f", false),
            (driven, "Cc y1 y3 1f\nRfb y3 y1 10k", false),
        ] {
            let c = parse_netlist(&format!(
                "{THREE_INVERTERS}\n{drive}\nC1 y1 0 12f\nC3 y3 0 12f\n{plates}"
            ))?;
            let islands = c.vx_islands("vx", c.node("vdd").unwrap(), &[])?;
            assert_eq!(islands.weak_pairs(), usize::from(weak));
            for name in ["y1", "y2", "y3"] {
                let row = c.node(name).unwrap();
                assert_eq!(islands.is_digital(row), weak, "{name} {plates}");
                assert_eq!(islands.topology.can_cut[row.0], weak, "{name} {plates}");
            }
        }
        Ok(())
    }

    #[test]
    fn vx_crossing_budget_is_shared_and_needs_a_low_resistance_pull() -> Result<()> {
        let deck = format!(
            "{THREE_INVERTERS}\nVa a 0 pulse(0 1 1n 1p 1p 1n 2n)
             C1 y1 0 10f\nC2 y2 0 10f\nC3 y3 0 10f
             Ca y1 y2 1f\nCb y1 y3 1.1f"
        );
        for (text, pairs) in [
            (deck.clone(), 1),
            (deck.replace("vto=0.3", "vto=0.3 kp=1n"), 0),
        ] {
            let c = parse_netlist(&text)?;
            let islands = c.vx_islands("vx", c.node("vdd").unwrap(), &[])?;
            assert_eq!(islands.weak_pairs(), pairs);
            assert!(!islands.is_digital(c.node("y1").unwrap()));
            assert_eq!(Topology::new(&c)?.weak_pairs, 0);
        }
        Ok(())
    }

    #[test]
    fn vx_pass_channel_back_to_a_gate_closes_the_whole_feedback_loop() -> Result<()> {
        let c = parse_netlist(&DECK.replace("pass halo analog", "pass halo a"))?;
        let islands = classify(&c)?;
        for name in ["inv", "nand", "nor", "halo", "pass"] {
            assert!(
                !islands.is_digital(c.node(name).unwrap()),
                "missed SCC member {name}"
            );
        }
        assert!(islands.is_digital(c.node("other").unwrap()));
        Ok(())
    }

    #[test]
    fn vx_direct_analog_load_keeps_exactly_one_driver() -> Result<()> {
        let c = parse_netlist(
            "
.model n nmos level=1 vto=0.3
.model p pmos level=1 vto=-0.3
Vdd vdd 0 1
Va a 0 1
M1 y a vdd vdd p
M2 y a 0 0 n
M3 z y vdd vdd p
M4 z y 0 0 n
Cload z a 1p",
        )?;
        let islands = c.vx_islands("vx", c.node("vdd").unwrap(), &[])?;
        assert!(islands.is_digital(c.node("y").unwrap()));
        assert!(!islands.is_digital(c.node("z").unwrap()));
        Ok(())
    }

    #[test]
    fn vx_static_whitelist_and_analog_traps() -> Result<()> {
        let c = parse_netlist(DECK)?;
        let islands = classify(&c)?;
        let digital = |name| islands.is_digital(c.node(name).unwrap());
        for name in ["inv", "nand", "nx", "nor", "px", "other"] {
            assert!(digital(name), "missed static gate {name}");
        }
        assert_eq!(islands.digital().len(), 4);
        for name in [
            "vdd", "a", "b", "halo", "pass", "tg", "boot", "sample", "tail", "l", "r", "qp", "qn",
            "s", "t", "f", "plate", "dyn", "footer", "loaded", "probed", "measured", "seed",
        ] {
            assert!(!digital(name), "classified trap {name}");
        }
        let devices: usize = islands
            .digital()
            .iter()
            .map(|&id| islands.plan().devices(id).len())
            .sum();
        assert_eq!(devices, 14);
        assert!(c.vx_islands("mx", c.node("vdd").unwrap(), &[]).is_err());
        assert!(c.vx_islands("vx", c.node("a").unwrap(), &[]).is_err());
        Ok(())
    }

    #[test]
    fn vx_floating_stack_and_wrong_polarity_stay_analog() -> Result<()> {
        let c = parse_netlist(
            "
.model n nmos level=1 vto=0.3
.model p pmos level=1 vto=-0.3
Vdd vdd 0 1
M1 y a vdd vdd p
M2 y b vdd vdd p
M3 y a mid 0 n
M4 mid b 0 0 n
M5 z a 0 0 n
M6 z b 0 0 n
M7 z a midp vdd p
M8 midp b vdd vdd p
M9 bad a vdd vdd p
M10 bad b 0 0 n
M11 rev a vdd vdd n
M12 rev a 0 0 p
M13 wrongbody a vdd b p
M14 wrongbody a 0 0 n
M15 tap a vdd vdd p
M16 tap a 0 0 n
Rtap tap b 1k",
        )?;
        assert!(c
            .vx_islands("vx", c.node("vdd").unwrap(), &[])?
            .digital()
            .is_empty());
        Ok(())
    }

    fn trace(t: &mut Trace<'_>, time: f64, x: &[f64], residual: f64) -> Result<()> {
        t.observe(time, x)?;
        t.observe(time + 1., x)?;
        t.balance(residual, 1.);
        Ok(())
    }

    #[test]
    fn vx_strobe_cannot_begin_before_the_last_commit() -> Result<()> {
        let c = parse_netlist(DECK)?;
        let islands = classify(&c)?;
        let mut monitor = islands.monitor([0.3, 0.7], 0.25, 0.05, 3)?;
        let mut x = c.initial();
        x[islands.vdd.0] = 1.;
        let decision = c.node("pass").unwrap();
        assert!(!monitor.step(&mut (), 0., 1., |_, _, t| trace(t, 0., &x, 0.))?);
        assert!(monitor.add_strobe(decision, 1.25, 0.5, 0.25).is_err());
        assert!(monitor.add_strobe(decision, 0.5, 0., 0.).is_err());
        assert!(monitor.strobes.is_empty());
        monitor.add_strobe(decision, 1.25, 0.25, 0.)?;
        assert!(monitor.step(&mut (), 1., 2., |_, _, t| trace(t, 1., &x, 0.))?);
        assert_eq!(monitor.counts().strobe, 1);
        Ok(())
    }

    #[test]
    fn vx_faults_reject_restore_count_and_requalify() -> Result<()> {
        let c = parse_netlist(DECK)?;
        let islands = classify(&c)?;
        let mut clean = c.initial();
        clean[islands.vdd.0] = 1.;
        let a = c.node("a").unwrap();
        for fault in [DWELL, RAIL, CHARGE, STROBE, DWELL | RAIL | CHARGE | STROBE] {
            let mut monitor = islands.monitor([0.3, 0.7], 0.25, 0.05, 3)?;
            if fault & STROBE != 0 {
                // Step [0,1] touches the inclusive guard boundary.
                monitor.add_strobe(c.node("pass").unwrap(), 1.25, 0.25, 0.25)?;
            }
            let mut state = (vec![7., 8.], vec![0.5], 42usize);
            let original = state.clone();
            let mut calls = 0;
            let retried = monitor.step(&mut state, 0., 1., |s, active, t| {
                calls += 1;
                assert_eq!(*s, original);
                if active.is_empty() {
                    assert_eq!(calls, 2);
                    s.2 += 1;
                    return trace(t, 0., &clean, 0.);
                }
                s.0.fill(17.);
                s.1.push(13.);
                s.2 = 99;
                let mut x = clean.clone();
                if fault & DWELL != 0 {
                    x[a.0] = 0.5;
                }
                if fault & RAIL != 0 {
                    x[islands.vdd.0] = 0.9;
                }
                trace(t, 0., &x, if fault & CHARGE != 0 { 2e-12 } else { 0. })
            })?;
            assert!(retried);
            assert_eq!(calls, 2);
            assert_eq!(state, (original.0, original.1, 43));
            let expected = Demotions {
                retries: 1,
                dwell: u64::from(fault & DWELL != 0),
                rail: u64::from(fault & RAIL != 0),
                charge: u64::from(fault & CHARGE != 0),
                strobe: u64::from(fault & STROBE != 0),
                invalid: 0,
            };
            assert_eq!(monitor.counts(), expected);
            if fault == STROBE {
                let other = islands.topology.owner[c.node("other").unwrap().0].unwrap();
                assert_eq!(monitor.active(), [other], "fan-in must cross the halo");
            }
            // The hold window also covers [1,2], so start the quiet count
            // after it for the strobe case.
            let delay = usize::from(fault & STROBE != 0);
            for k in 1..=3 + delay {
                assert!(monitor.active().len() < islands.digital().len());
                let start = k as f64;
                assert!(
                    !monitor.step(&mut state, start, start + 1., |_, _, t| trace(
                        t, start, &clean, 0.
                    ))?
                );
            }
            assert_eq!(monitor.active(), islands.digital());
            assert_eq!(monitor.counts(), expected);
        }
        Ok(())
    }

    #[test]
    fn vx_dwell_spans_steps_and_failed_retry_restores_history() -> Result<()> {
        let c = parse_netlist(DECK)?;
        let islands = classify(&c)?;
        let mut monitor = islands.monitor([0.25, 0.75], 1., 0.125, 2)?;
        let mut x = c.initial();
        x[islands.vdd.0] = 0.875;
        x[c.node("a").unwrap().0] = 0.5;
        let mut state = 0;
        assert!(!monitor.step(&mut state, 0., 1., |_, _, t| trace(t, 0., &x, 1e-12))?);
        assert!(monitor
            .step(&mut state, 1., 2., |s, active, t| {
                *s += 1;
                if active.is_empty() {
                    return Err(error("injected Newton failure"));
                }
                trace(t, 1., &x, 0.)
            })
            .is_err());
        assert_eq!(state, 0);
        assert_eq!(monitor.counts().dwell, 1);
        assert!(monitor.active().len() < islands.digital().len());
        assert!(!monitor.step(&mut state, 1., 2., |_, _, t| trace(t, 1., &x, 0.))?);
        assert_eq!(monitor.counts().dwell, 1);

        let mut sweep = islands.monitor([0.25, 0.75], 0.4, 0.125, 2)?;
        assert!(sweep.step(&mut state, 0., 1., |_, _, t| {
            for v in [0., 1.] {
                x[c.node("a").unwrap().0] = v;
                t.observe(v, &x)?;
            }
            t.balance(0., 0.);
            Ok(())
        })?);
        assert_eq!(sweep.counts().dwell, 1);
        Ok(())
    }
}
