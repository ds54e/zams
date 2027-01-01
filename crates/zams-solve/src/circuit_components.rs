//! Structural connectivity of the assembled circuit in its original MNA coordinates.
use super::{Circuit, Kvl, Node, SmoothCurrent, Source, GROUND};
use crate::{error, Result};
use std::collections::{BTreeMap, BTreeSet};

#[path = "ccc.rs"]
pub(crate) mod ccc;

/// An independent source fixing a rail relative to ground.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DcBoundary {
    pub rail: Node,
    /// Source current in the original positive-to-negative orientation.
    pub branch: Node,
    /// V(rail) relative to ground, including the source polarity.
    pub voltage: f64,
}

/// Every MNA unknown occurs once, either in a component or in a DC boundary.
#[derive(Clone, Debug, PartialEq)]
pub struct CircuitComponents {
    /// Each component is sorted by row index. Components are ordered by first row.
    pub components: Vec<Vec<Node>>,
    /// Shared supplies, in rail index order. Ground is implicit.
    pub dc_boundaries: Vec<DcBoundary>,
}

/// Why a voltage law cannot be removed as a grounded, independent DC supply.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum BoundaryVetoReason {
    /// The law lacks a single non-ground terminal.
    NotGroundReferenced,
    Probed(Node),
    InitialCondition(Node),
    ClosedContact(Node),
    CurrentRowAsRail,
    CompetingVoltageLaws,
    AcExcitation,
    TimeDependentSource,
    NotIndependentVoltageSource,
    ControlledVoltageLaw,
    /// Another element reads the branch current or contributes to its equation.
    BranchUsedByOtherElement,
}

/// Rejected KVL branch with its original positive and negative terminals.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BoundaryVeto {
    pub branch: Node,
    pub positive: Node,
    pub negative: Node,
    /// Distinct vetoes, in enum order and then row order.
    pub reasons: Vec<BoundaryVetoReason>,
}

/// Structural partition and the voltage laws that remain inside its components.
#[derive(Clone, Debug, PartialEq)]
pub struct IslandReport {
    pub topology: CircuitComponents,
    /// One entry per rejected KVL branch, in branch row order.
    pub vetoes: Vec<BoundaryVeto>,
}

#[derive(Clone, Copy)]
pub(super) enum Stamp {
    Linear(usize),
    Source(usize),
    Capacitor,
    Device(usize),
    Native(usize),
    Other,
}

impl Stamp {
    // branch_kvl emits the terminal KCL term immediately before the KVL term.
    fn belongs_to(self, k: &Kvl) -> bool {
        match self {
            Self::Linear(i) => i == k.voltage_term - 1 || i == k.voltage_term,
            Self::Source(i) => k.source == Some(i),
            Self::Capacitor | Self::Device(_) | Self::Native(_) | Self::Other => false,
        }
    }
}

impl Circuit {
    // Independent piecewise-linear sources fix the terminal voltage at
    // every corner. A behavioral source may also have a constant KVL offset,
    // so only exempt DC rows registered as independent sources.
    pub(crate) fn prescribed_stresses(&self) -> impl Fn(Node, Node) -> bool {
        // Voltage differences within a component are signed sums of
        // piecewise-linear drives. Track the DC-only subgraph separately.
        let c = &self.core;
        let ground = c.init.len();
        let mut fixed = Components::new(ground + 1);
        let mut dc = Components::new(ground + 1);
        let independent: BTreeSet<_> = c.named_sources.values().map(|s| s.index).collect();
        let index = move |v: Node| v.0.min(ground);
        let mut meters = BTreeMap::new();
        for law in &c.kvl {
            let Some(i) = law.source else { continue };
            if law.control_term.is_some() {
                continue;
            }
            let (_, _, a, b, _) = c.linear_branches[law.voltage_term];
            match c.sources[i].2 {
                Source::Dc(v) if independent.contains(&i) => {
                    dc.join(index(a), index(b));
                    if v == 0. {
                        meters.entry(a).or_insert_with(Vec::new).push((b, law));
                        meters.entry(b).or_insert_with(Vec::new).push((a, law));
                    }
                }
                Source::Pwl(_) | Source::RepeatingPwl(_) | Source::Pulse(_) => (),
                _ => continue,
            }
            fixed.join(index(a), index(b));
        }
        let roots: Vec<_> = (0..=ground).map(|i| fixed.root(i)).collect();
        let prescribed = move |a: Node, b: Node| roots[index(a)] == roots[index(b)];
        // For an isolated, charge-free MOS1 drain at fixed Vds and
        // Vbs, Id is monotone in Vgs on each ramp. A zero-volt meter
        // carries exactly that current only if nothing else taps the drain.
        let mut resolved = BTreeSet::new();
        if !meters.is_empty() && !c.mos1_group.is_empty() {
            let mut taps = vec![0usize; ground];
            self.visit_connections(|stamp, pins| {
                for &pin in pins {
                    if pin != GROUND
                        && meters.get(&pin).is_some_and(|edges| {
                            edges.iter().all(|(_, law)| !stamp.belongs_to(law))
                        })
                    {
                        taps[pin.0] += 1;
                    }
                }
            });
            for (id, m) in &c.mos1_group {
                let [d, g, s, b] = m.terminals;
                if d != GROUND
                    && taps[d.0] == 1
                    && !c.devices[*id].0.has_nonlinear_charge()
                    && prescribed(g, s)
                    && dc.root(index(d)) == dc.root(index(s))
                    && dc.root(index(b)) == dc.root(index(s))
                {
                    // Follow the unique untapped series path. A junction
                    // or another load invalidates the branch-current proof.
                    let mut at = d;
                    let mut from = None;
                    while at != GROUND && (at == d || taps[at.0] == 0) {
                        let mut edges = meters[&at].iter().filter(|(_, law)| Some(law.row) != from);
                        let Some(&(next, law)) = edges.next() else {
                            break;
                        };
                        if edges.next().is_some() || !resolved.insert(law.row) {
                            break;
                        }
                        from = Some(law.row);
                        at = next;
                    }
                }
            }
        }
        move |p, n| {
            prescribed(p, n) || grounded_rail(p, n).is_some_and(|(i, _)| resolved.contains(&i))
        }
    }

    /// Find electrically decoupled groups using structural device connections.
    /// Pass every externally probed voltage or branch current. Ground always
    /// separates groups. A directly grounded independent DC voltage source
    /// also separates groups when neither its rail nor its current is probed
    /// and no other element uses its current row. A nonzero AC excitation,
    /// time-dependent drive or controlled voltage law stays in the graph.
    ///
    /// Includes private and isolated unknowns. Multi-terminal models and
    /// switches conservatively couple all their terminals in every state.
    /// This query uses topology alone and does not evaluate device laws.
    pub fn connected_components(&self, probes: &[Node]) -> Result<CircuitComponents> {
        self.component_analysis(probes, None)
    }

    /// Explain the same cuts as [Self::connected_components] for the same probes.
    /// Reasons and memberships refer to original MNA rows. Other elements retain
    /// their structural connections and are never candidates for a DC rail cut.
    pub fn island_report(&self, probes: &[Node]) -> Result<IslandReport> {
        let mut vetoes = Vec::new();
        let topology = self.component_analysis(probes, Some(&mut |veto| vetoes.push(veto)))?;
        Ok(IslandReport { topology, vetoes })
    }

    fn component_analysis(
        &self,
        probes: &[Node],
        veto: Option<&mut dyn FnMut(BoundaryVeto)>,
    ) -> Result<CircuitComponents> {
        let dim = self.core.init.len();
        let dc_boundaries = self.find_boundaries(probes, veto)?;
        let mut boundary = vec![false; dim];
        for b in &dc_boundaries {
            boundary[b.rail.0] = true;
            boundary[b.branch.0] = true;
        }
        let mut sets = Components::new(dim);
        self.visit_topology(|_, pins| {
            let mut local = pins
                .iter()
                .copied()
                .filter(|&p| p != GROUND && !boundary[p.0]);
            if let Some(first) = local.next() {
                for p in local {
                    sets.join_ordered(first.0, p.0);
                }
            }
        });
        Ok(CircuitComponents {
            components: sets.ordered_groups(&boundary),
            dc_boundaries,
        })
    }

    fn dc_boundaries(
        &self,
        probes: &[Node],
        mut veto: impl FnMut(BoundaryVeto),
    ) -> Result<Vec<DcBoundary>> {
        self.find_boundaries(probes, Some(&mut veto))
    }

    // The caller checks the path to ground. Retain all other boundary
    // vetoes, especially branch-current consumers.
    pub(super) fn unobserved_voltage_laws(&self, allow_stacked_drives: bool) -> Result<Vec<bool>> {
        use BoundaryVetoReason::{NotGroundReferenced, TimeDependentSource};
        let mut allowed = vec![false; self.core.init.len()];
        for dc in self.dc_boundaries(&[], |law| {
            allowed[law.branch.0] = match law.reasons.as_slice() {
                [TimeDependentSource] | [NotGroundReferenced] => true,
                [NotGroundReferenced, TimeDependentSource] => allow_stacked_drives,
                _ => false,
            };
        })? {
            allowed[dc.branch.0] = true;
        }
        Ok(allowed)
    }

    // A prescribed rail can extend through a chain of zero-volt meters.
    pub(crate) fn unobserved_source_currents(&self) -> Result<Vec<bool>> {
        let c = &self.core;
        let ground = c.init.len();
        let mut allowed = self.unobserved_voltage_laws(false)?;
        let mut fixed = Components::new(ground + 1);
        let mut meters = Vec::new();
        for law in &c.kvl {
            let row = law.row.0;
            if !allowed[row] {
                continue;
            }
            let (_, _, p, n, _) = c.linear_branches[law.voltage_term];
            if let Some((rail, _)) = grounded_rail(p, n) {
                fixed.join(ground, rail.0);
            } else if p != n
                && !c.current_rows[p.0]
                && !c.current_rows[n.0]
                && law
                    .source
                    .is_some_and(|s| matches!(c.sources[s].2, Source::Dc(0.)))
            {
                fixed.join(p.0, n.0);
                meters.push((row, p));
            } else {
                allowed[row] = false;
            }
        }
        let reference = fixed.root(ground);
        for (row, pin) in meters {
            allowed[row] = fixed.root(pin.0) == reference;
        }
        Ok(allowed)
    }

    fn find_boundaries(
        &self,
        probes: &[Node],
        mut veto: Option<&mut dyn FnMut(BoundaryVeto)>,
    ) -> Result<Vec<DcBoundary>> {
        use BoundaryVetoReason::*;
        let core = &self.core;
        let dim = core.init.len();
        if probes.iter().any(|&p| p != GROUND && p.0 >= dim) {
            return Err(error("unknown component probe row"));
        }
        if core.kvl.is_empty() {
            return Ok(Vec::new());
        }
        // Most callers need only the cut. Build explanations on request.
        let explain = veto.is_some();
        let mut blocked = vec![false; dim];
        let mut protected = BTreeMap::<Node, Vec<BoundaryVetoReason>>::new();
        let mut protect = |row: Node, reason| {
            if row == GROUND {
                return;
            }
            blocked[row.0] = true;
            if !explain {
                return;
            }
            let reasons = protected.entry(row).or_default();
            if !reasons.contains(&reason) {
                reasons.push(reason);
            }
        };
        for &p in probes {
            protect(p, Probed(p));
        }
        for &p in &core.ic_nodes {
            protect(p, InitialCondition(p));
        }
        for t in self.transitions.iter() {
            protect(t.branch, TimeDependentSource);
        }
        for (name, &row) in &core.branches {
            match core.named_sources.get(name) {
                None => protect(row, NotIndependentVoltageSource),
                Some(s) if s.ac != Default::default() => protect(row, AcExcitation),
                _ => {}
            }
        }
        for &(keep, tie) in &core.shorts {
            for p in [keep, tie].into_iter().filter(|&p| p != GROUND) {
                protect(p, ClosedContact(p));
            }
        }

        let mut rails = vec![false; dim];
        for k in &core.kvl {
            let (_, _, p, n, _) = core.linear_branches[k.voltage_term];
            if let Some((rail, _)) = grounded_rail(p, n) {
                if std::mem::replace(&mut rails[rail.0], true) {
                    protect(rail, CompetingVoltageLaws);
                }
            }
        }

        let owner = self.exclusive_branches();
        let mut dc_boundaries = Vec::new();
        for k in &core.kvl {
            let (_, _, p, n, _) = core.linear_branches[k.voltage_term];
            let rail = grounded_rail(p, n);
            let mut denied = blocked[k.row.0] || rail.is_some_and(|(r, _)| blocked[r.0]);
            let mut reasons = Vec::new();
            let mut reject = |reason| {
                denied = true;
                if explain {
                    reasons.push(reason);
                }
            };
            if owner[k.row.0].is_none() {
                reject(BranchUsedByOtherElement);
            }
            if let Some((rail, _)) = rail {
                if core.current_rows[rail.0] {
                    reject(CurrentRowAsRail);
                }
            } else {
                reject(NotGroundReferenced);
            }
            if k.control_term.is_some() {
                reject(ControlledVoltageLaw);
            }
            match k.source.map(|i| &core.sources[i].2) {
                Some(Source::Dc(v)) => {
                    if let Some((rail, sign)) = rail.filter(|_| !denied) {
                        dc_boundaries.push(DcBoundary {
                            rail,
                            branch: k.row,
                            voltage: sign * v,
                        });
                        continue;
                    }
                }
                Some(_) => reject(TimeDependentSource),
                None if k.control_term.is_none() => reject(NotIndependentVoltageSource),
                None => {}
            }
            let Some(veto) = &mut veto else { continue };
            for row in [Some(k.row), rail.map(|(r, _)| r)].into_iter().flatten() {
                if let Some(others) = protected.get(&row) {
                    reasons.extend_from_slice(others);
                }
            }
            reasons.sort_unstable();
            reasons.dedup();
            veto(BoundaryVeto {
                branch: k.row,
                positive: p,
                negative: n,
                reasons,
            });
        }
        dc_boundaries.sort_unstable_by_key(|b| b.rail);

        Ok(dc_boundaries)
    }

    // A resistor-only divider between discrete levels has no independent
    // curvature. Cut at the prescribed outputs, then veto entire networks
    // touched by a dynamic source, a storage element or another device.
    pub(super) fn resistive_step_outputs(&self) -> Vec<Node> {
        let dim = self.core.init.len();
        let mut prescribed = vec![false; dim];
        for &(_, p, n) in &self.core.stepped_voltages {
            if let Some((pin, _)) = grounded_rail(p, n) {
                prescribed[pin.0] = true;
            }
        }
        let free = |p: Node| p != GROUND && !prescribed[p.0];
        let veto = dim;
        let mut sets = Components::new(dim + 1);
        let mut taps = Vec::new();
        self.visit_connections(|stamp, pins| {
            if let (Stamp::Linear(_), &[p, n, a, b]) = (stamp, pins) {
                if (p, n) == (a, b) {
                    if free(p) && free(n) {
                        sets.join(p.0, n.0);
                    } else if p != GROUND && n != GROUND && free(p) != free(n) {
                        taps.push(if free(p) { p.0 } else { n.0 });
                    }
                    return;
                }
            }
            for &pin in pins {
                if free(pin) {
                    sets.join(veto, pin.0);
                }
            }
        });
        prescribed.push(false); // veto sentinel
        for tap in taps {
            prescribed[sets.root(tap)] = true;
        }
        prescribed[sets.root(veto)] = false;
        (0..dim)
            .filter(|&i| prescribed[sets.root(i)])
            .map(Node)
            .collect()
    }

    // The local KCL chord sees every nonlinear load on a return rail.
    // If its source is the component's only ground tie, those currents
    // cancel in the component sum. They cannot bend the source current.
    pub(super) fn local_references(&self, rails: &[(usize, usize)]) -> BTreeSet<Node> {
        let c = &self.core;
        // Only use the cut for known, current-conserving terminal stamps.
        if rails.is_empty()
            || self.traits().osdi
            || c.devices.len() != c.bjts.len() + c.mos1_group.len() + c.diode_charge_count
            || c.devices
                .iter()
                .any(|d| d.0.has_nonlinear_charge() && !d.0.charge_conserving_terminals())
            || c.controlled_sources != 0
            || !c.numerical_shunts.is_empty()
        {
            return BTreeSet::new();
        }
        let ground = c.init.len();
        let mut sets = Components::new(ground + 1);
        let mut candidate = vec![false; ground];
        for &(_, j) in rails {
            candidate[j] = true;
        }
        for law in &c.kvl {
            if !candidate[law.row.0] {
                let (_, _, p, n, _) = c.linear_branches[law.voltage_term];
                sets.join(p.0.min(ground), n.0.min(ground));
            }
        }
        // A floating capacitor transfers current within the component.
        // Include both plates, even for device charge with no DC path.
        // A plate at ground is a real return and vetoes the cut.
        self.visit_connections(|stamp, pins| {
            // An open current probe provides no return path. Voltage
            // sources still connect their terminals through KVL above.
            if matches!(stamp, Stamp::Source(i) if matches!(c.sources[i].2, Source::Dc(0.))) {
                return;
            }
            if let Stamp::Linear(i) = stamp {
                // Include every two-terminal conductance. Even with ISS
                // and CJS zero, substrate GMIN can carry a nonlinear
                // collector waveform to ground. KVL is handled above.
                let (p, n, a, b, g) = c.linear_branches[i];
                if g != 0. && (p, n) == (a, b) {
                    sets.join(p.0.min(ground), n.0.min(ground));
                }
                return;
            }
            let mut first = None;
            for (row, &pin) in pins.iter().enumerate() {
                if let Stamp::Device(i) = stamp {
                    let dev = &c.devices[i].0;
                    if !(0..pins.len())
                        .any(|j| dev.resist_entry(row, j) || dev.charge_entry(row, j))
                    {
                        continue;
                    }
                }
                let index = pin.0.min(ground);
                sets.join(*first.get_or_insert(index), index);
            }
        });
        let mut ties = vec![0; ground + 1];
        for &(i, _) in rails {
            ties[sets.root(i)] += 1;
        }
        let reference = sets.root(ground);
        rails
            .iter()
            .filter_map(|&(i, _)| {
                let root = sets.root(i);
                (root != reference && ties[root] == 1).then_some(Node(i))
            })
            .collect()
    }

    // A branch with an otherwise resistive KCL row can follow the
    // interpolated voltages after a restart. A resistor may lead to a
    // switched or reactive load, so propagate vetoes through resistors
    // without joining independent networks through ground.
    pub(crate) fn resistively_loaded_branches(&self) -> Vec<bool> {
        let c = &self.core;
        let veto = c.init.len();
        let mut sets = Components::new(veto + 1);
        let mut branches = vec![0usize; veto];
        self.visit_connections(|stamp, pins| {
            let rows = match stamp {
                Stamp::Linear(_) => {
                    let [p, n, a, b] = pins else { unreachable!() };
                    if (p, n) == (a, b) {
                        if *p != GROUND && *n != GROUND {
                            sets.join(p.0, n.0);
                        }
                        return;
                    }
                    // KVL branch current injected into the terminal pair.
                    if *b == GROUND && *a != GROUND && self.source_branch(a.0) {
                        for &node in &[*p, *n] {
                            if node != GROUND {
                                branches[node.0] += 1;
                            }
                        }
                        return;
                    }
                    &pins[..2]
                }
                _ => pins,
            };
            for &node in rows {
                if node != GROUND {
                    sets.join(veto, node.0);
                }
            }
        });
        let mut resistive = vec![false; veto];
        for law in &c.kvl {
            let (_, _, p, n, _) = c.linear_branches[law.voltage_term];
            resistive[law.row.0] = [p, n].into_iter().any(|node| {
                node != GROUND && branches[node.0] == 1 && sets.root(node.0) != sets.root(veto)
            });
        }
        resistive
    }

    // Check all branch currents in one topology pass, including series meters.
    pub(super) fn exclusive_branches(&self) -> Vec<Option<&Kvl>> {
        let mut owner = vec![None; self.core.init.len()];
        for k in &self.core.kvl {
            owner[k.row.0] = Some(k);
        }
        self.visit_topology(|stamp, pins| {
            for &p in pins.iter().filter(|&&p| p != GROUND) {
                if let Some(k) = owner[p.0] {
                    let own_control =
                        matches!(stamp, Stamp::Linear(i) if Some(i) == k.control_term);
                    if !own_control && !stamp.belongs_to(k) {
                        owner[p.0] = None;
                    }
                }
            }
        });
        owner
    }

    // A time-only behavioral step has a fixed edge. Euler captures the
    // entire transfer. Settling may replace its average current with the
    // outgoing current, but no other state or control may change on tape.
    pub(crate) fn prescribed_voltage_step(
        &self,
        first: &[f64],
        last: &[f64],
        settled: &[f64],
    ) -> bool {
        let mut steps = self.voltage_steps(first, last).peekable();
        if steps.peek().is_none() {
            return false;
        }
        let mut changes: BTreeSet<_> = last
            .iter()
            .zip(settled)
            .enumerate()
            .filter_map(|(i, (x, y))| (x != y).then_some(Node(i)))
            .collect();
        for row in steps {
            if !self.core.devices.iter().any(|device| {
                let dev = &device.0;
                dev.nodes() == [GROUND, row]
                    && dev.behavioral_source().is_some()
                    && !dev.has_nonlinear_charge()
                    && !dev.resist_entry(1, 1)
            }) {
                return false;
            }
            if changes.remove(&row) {
                // Only the behavioral stamp itself may reference this
                // current outside the KVL branch and its RHS placeholder.
                let Ok(i) = self.core.kvl.binary_search_by_key(&row, |k| k.row) else {
                    return false;
                };
                let mut users = 0;
                self.visit_connections(|stamp, pins| {
                    if !stamp.belongs_to(&self.core.kvl[i]) && pins.contains(&row) {
                        users += 1;
                    }
                });
                if users != 1 {
                    return false;
                }
            }
        }
        changes.is_empty()
    }

    pub(super) fn branch_used_by_other_element(&self, kvl: &Kvl) -> bool {
        let mut used = false;
        self.visit_connections(|stamp, pins| {
            used |= !stamp.belongs_to(kvl) && pins.contains(&kvl.row);
        });
        used
    }

    // A conductance lists its terminal pair twice as both rows and controls.
    // Connectivity and membership checks only need to see the pair once.
    fn visit_topology(&self, mut visit: impl FnMut(Stamp, &[Node])) {
        self.visit_connections(|stamp, pins| match pins {
            [p, n, a, b] if p == a && n == b => visit(stamp, &pins[..2]),
            _ => visit(stamp, pins),
        });
    }

    // Include controls, history and private rows even where an instantaneous
    // Jacobian has a zero entry (an open switch or the far end of a line).
    pub(super) fn visit_connections(&self, visit: impl FnMut(Stamp, &[Node])) {
        self.visit_stamps(true, visit);
    }

    pub(super) fn visit_stamps(&self, include_sensors: bool, mut visit: impl FnMut(Stamp, &[Node])) {
        let c = &self.core;
        for (i, &(p, n, a, b, _)) in c.linear_branches.iter().enumerate() {
            visit(Stamp::Linear(i), &[p, n, a, b]);
        }
        for (i, &(p, n, _)) in c.sources.iter().enumerate() {
            visit(Stamp::Source(i), &[p, n]);
        }
        for &(p, n, _) in &c.capacitors {
            visit(Stamp::Capacitor, &[p, n]);
        }
        for d in &c.diodes {
            visit(Stamp::Other, &[d.p, d.n]);
        }
        for (i, d) in c.devices.iter().enumerate() {
            visit(Stamp::Device(i), d.0.nodes());
        }
        let mut pins = Vec::new();
        for (i, layout) in c.layouts.iter().enumerate() {
            pins.clear();
            pins.extend(layout.rows().iter().copied().map(Node));
            visit(Stamp::Native(i), &pins);
        }
        let mut element = |pins: &[Node]| visit(Stamp::Other, pins);
        for SmoothCurrent(p, n, _) in &c.smooth {
            element(&[*p, *n]);
        }
        for &(p, n) in &c.shorts {
            element(&[p, n]);
        }
        for (i, s) in self.switches.iter().enumerate() {
            let branch = c.switch_branches.get(&i).copied().unwrap_or(GROUND);
            if include_sensors {
                let (a, b) = s.control.unwrap_or((GROUND, GROUND));
                element(&[s.p, s.n, a, b, branch]);
            } else {
                element(&[s.p, s.n, branch]);
            }
        }
        for d in self.drivers.iter() {
            if include_sensors || d.coupling != super::Coupling::Sense {
                element(&[d.vdd, d.pad, d.vss]);
            }
        }
        for port in &c.ports {
            element(&[port.dd, port.currents[0]]);
            element(&[port.ss, port.currents[1]]);
            for &i in &port.drivers {
                let d = &self.drivers[i];
                element(&[d.pad, port.currents[0], port.currents[1]]);
            }
        }
        for line in &c.tlines {
            let s = line.spec;
            element(&[s.p1, s.n1, s.p2, s.n2, line.currents[0], line.currents[1]]);
        }
        if include_sensors {
            for tap in &c.delay_taps {
                element(&[tap.a, tap.y]);
            }
        }
        for waves in &c.wave_rows {
            element(waves);
        }
        for port in &c.norton_ports {
            if include_sensors {
                element(&[port.node, port.return_node, port.ref_node]);
            } else {
                element(&[port.node, port.return_node]);
            }
        }
    }
}

impl Circuit {
    /// Check ideal connections after all elements are known, including a proposed
    /// contact closure before it mutates either the topology or stored charge.
    pub(super) fn check_norton_shorts(&self, closure: Option<(Node, Node)>) -> Result<()> {
        let c = &self.core;
        let mut floating = c.norton_ports.iter().filter(|p| p.return_node != GROUND);
        if floating.clone().next().is_none() {
            return Ok(());
        }
        let ground = c.init.len();
        let mut sets = Components::new(ground + 1);
        for (p, n) in c.shorts.iter().copied().chain(closure) {
            sets.join(p.0.min(ground), n.0.min(ground));
        }
        let ac: BTreeSet<_> = c
            .named_sources
            .values()
            .filter(|s| s.ac != Default::default())
            .map(|s| s.index)
            .collect();
        let moving: BTreeSet<_> = self.transitions.iter().map(|tr| tr.branch).collect();
        let mut wires = BTreeMap::new();
        for k in &c.kvl {
            let Some(i) = k.source else { continue };
            if matches!(c.sources[i].2, Source::Dc(0.))
                && k.control_term.is_none()
                && !ac.contains(&i)
                && !moving.contains(&k.row)
            {
                wires.insert(k.row, k);
            }
        }
        // Another element may write to the branch equation of an apparent
        // zero-volt source. Reading its current as a control is harmless.
        if !wires.is_empty() {
            self.visit_connections(|stamp, pins| {
                let rows = match stamp {
                    Stamp::Linear(_) => &pins[..2],
                    _ => pins,
                };
                for row in rows {
                    if wires.get(row).is_some_and(|k| !stamp.belongs_to(k)) {
                        wires.remove(row);
                    }
                }
            });
            for k in wires.values() {
                let (_, _, p, n, _) = c.linear_branches[k.voltage_term];
                sets.join(p.0.min(ground), n.0.min(ground));
            }
        }
        if floating.any(|port| sets.root(port.node.0) == sets.root(port.return_node.0)) {
            return Err(error("Norton terminals are shorted together"));
        }
        Ok(())
    }
}

pub(super) fn grounded_rail(p: Node, n: Node) -> Option<(Node, f64)> {
    match (p, n) {
        (GROUND, rail) if rail != GROUND => Some((rail, -1.)),
        (rail, GROUND) if rail != GROUND => Some((rail, 1.)),
        _ => None,
    }
}

#[derive(Debug)]
pub(super) struct Components {
    parent: Vec<usize>,
}

impl Components {
    pub(super) fn new(dim: usize) -> Self {
        Self {
            parent: (0..dim).collect(),
        }
    }

    pub(super) fn reset(&mut self, dim: usize) {
        self.parent.clear();
        self.parent.extend(0..dim);
    }

    pub(super) fn root(&mut self, mut i: usize) -> usize {
        while self.parent[i] != i {
            self.parent[i] = self.parent[self.parent[i]];
            i = self.parent[i];
        }
        i
    }

    pub(super) fn join(&mut self, a: usize, b: usize) {
        let a = self.root(a);
        let b = self.root(b);
        self.parent[b] = a;
    }

    // Only the structural partition needs this ordering. Other users of join
    // can require a particular representative (for example a sentinel row).
    fn join_ordered(&mut self, a: usize, b: usize) {
        let a = self.root(a);
        let b = self.root(b);
        self.parent[a.max(b)] = a.min(b);
    }

    fn ordered_groups(mut self, boundary: &[bool]) -> Vec<Vec<Node>> {
        // Each non-root points to a smaller row, already replaced with its
        // group index. Reuse the forest and size every output exactly once.
        let mut sizes = Vec::new();
        for (i, &skip) in boundary.iter().enumerate() {
            if !skip {
                let parent = self.parent[i];
                debug_assert!(parent <= i && !boundary[parent]);
                let group = if parent == i {
                    sizes.push(0);
                    sizes.len() - 1
                } else {
                    self.parent[parent]
                };
                self.parent[i] = group;
                sizes[group] += 1;
            }
        }
        let mut groups: Vec<_> = sizes.into_iter().map(Vec::with_capacity).collect();
        for (i, group) in self.parent.into_iter().enumerate() {
            if !boundary[i] {
                groups[group].push(Node(i));
            }
        }
        groups
    }
}
