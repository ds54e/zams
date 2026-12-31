//! Certify signed linear capacitor stamps independently of device charge laws.
use super::{
    assemble_linear, circuit_components::Components, sens, Circuit, CircuitBuilder, Matrix, Node,
    GROUND,
};
use crate::detmath;
use crate::{error, linear::two_sum, Result};
use std::collections::{BTreeMap, BTreeSet};

const REL_TOL: f64 = 1e-12;

#[derive(Clone, Copy, Default)]
struct Sum {
    high: f64,
    low: f64,
}

impl Sum {
    fn add(&mut self, value: f64) {
        let (high, low) = two_sum(self.high, value);
        self.high = high;
        self.low += low;
    }

    fn value(self) -> f64 {
        self.high + self.low
    }
}

#[derive(Clone, Copy, Default)]
struct Shunt {
    signed: Sum,
    magnitude: f64,
}

pub(super) fn node_name(names: &crate::names::Nodes, node: Node) -> String {
    if node == GROUND {
        return "0".into();
    }
    names
        .iter()
        .find(|&(_, &n)| n == node)
        .map_or_else(|| format!("row {}", node.0), |(name, _)| name.to_owned())
}

impl Circuit {
    // Only a path to ground through the selected independent voltage laws
    // and ideal jumpers fixes an absolute voltage.
    pub(super) fn fixed_voltages(
        &self,
        include: impl Fn(Node) -> bool,
    ) -> impl Iterator<Item = usize> {
        let dim = self.core.init.len();
        let mut sets = Components::new(dim + 1);
        let sources = self.startup_voltage_sources().map(|(law, _)| {
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            (law.row, p, n)
        });
        for (row, p, n) in sources.chain(self.ideal_jumpers()) {
            if include(row) {
                sets.join(p.0.min(dim), n.0.min(dim));
            }
        }
        let ground = sets.root(dim);
        (0..dim).filter(move |&i| sets.root(i) == ground)
    }

    pub(super) fn validate_capacitance(&self) -> Result<()> {
        let dim = self.core.q.lin.dim();
        let mut fixed = vec![false; dim];
        for i in self.fixed_voltages(|_| true) {
            fixed[i] = true;
        }
        // Sum magnitudes before parallel cancellation, including returns to
        // fixed voltages. A remote shunt must not set this node's tolerance.
        let mut incident = vec![0.; dim];
        // Accumulate the reduced row sums directly from the stamps. Once
        // a small shunt is rounded out of Q's diagonal it cannot be recovered
        // by summing that row, even with compensated arithmetic.
        let mut shunts = vec![Shunt::default(); dim];
        let mut negative_edges = BTreeMap::new();
        let free = |node: Node| node != GROUND && !fixed[node.0];
        for &(p, n, c) in &self.core.capacitors {
            if c < 0. && free(p) && free(n) {
                *negative_edges
                    .entry((p.0.min(n.0), p.0.max(n.0)))
                    .or_insert(0.) -= c;
            }
            for (node, other) in [(p, n), (n, p)] {
                if free(node) {
                    incident[node.0] += c.abs();
                    if !free(other) {
                        let shunt = &mut shunts[node.0];
                        shunt.signed.add(c);
                        shunt.magnitude += c.abs();
                    }
                }
            }
        }
        // Q can also contain diode TT * GMIN. In that case reassemble only
        // capacitor stamps, preserving compensation even for tiny residuals.
        let capacitors;
        let q = if self.core.q.has_diffusion {
            let entries = self
                .core
                .capacitors
                .iter()
                .flat_map(|&(p, n, c)| CircuitBuilder::quad(p, n, p, n, c))
                .collect();
            capacitors = assemble_linear::<true>(dim, entries)?;
            &capacitors
        } else {
            &self.core.q.lin
        };
        // A parallel cancellation such as 0.1f + 0.7f - 0.8f can leave a
        // negative residual on a floating branch, too. Use only that pair's
        // magnitudes, and don't create a positive edge across a cancellation.
        let coupling = |i: usize, j: usize, v: f64| {
            if v > 0. {
                let negative = negative_edges[&(i.min(j), i.max(j))];
                let positive = negative - v;
                detmath::mul_add(REL_TOL, negative + positive, -v).min(0.)
            } else {
                detmath::mul_add(REL_TOL, -v, -v)
            }
        };
        let mut slot = vec![usize::MAX; dim];
        let mut nodes = Vec::new();
        for (index, &(p, n, c)) in self.core.capacitors.iter().enumerate() {
            if c >= 0. {
                continue;
            }
            // Parallel stamps may have cancelled the edge, splitting its ends.
            for start in [p, n] {
                if start == GROUND || fixed[start.0] || slot[start.0] != usize::MAX {
                    continue;
                }
                let failure = |i, reason: String| {
                    let name = self
                        .core
                        .sens_devices
                        .iter()
                        .find_map(|(name, device)| {
                            matches!(device, sens::Device::Capacitor(k) if *k == index)
                                .then_some(name.as_str())
                        })
                        .unwrap_or("capacitor");
                    error(format!(
                        "invalid capacitance: {name}: linear capacitance matrix is not positive \
                         semidefinite at node {} ({reason}). Check negative capacitance {c:e} F \
                         between {} and {} and its ground return",
                        node_name(&self.core.names, Node(i)),
                        node_name(&self.core.names, p),
                        node_name(&self.core.names, n)
                    ))
                };

                // Walk the free-voltage principal submatrix, skipping structural zeros.
                nodes.clear();
                nodes.push(start.0);
                slot[start.0] = 0;
                let mut trivial = true;
                let mut next = 0;
                while next < nodes.len() {
                    let i = nodes[next];
                    next += 1;
                    if !incident[i].is_finite() {
                        return Err(failure(i, "non-finite incident capacitance".into()));
                    }
                    trivial &= shunts[i].signed.value() >= 0.;
                    for &(j, value) in q.row(i) {
                        if !value.is_finite() {
                            return Err(failure(i, "non-finite parallel sum".into()));
                        }
                        if fixed[j] || value == 0. {
                            continue;
                        }
                        if i == j {
                            if value < -REL_TOL * incident[i] {
                                return Err(failure(i, format!("net capacitance {value:e} F")));
                            }
                        } else if coupling(i, j, value) != 0. {
                            trivial &= value < 0.;
                            if slot[j] == usize::MAX {
                                slot[j] = nodes.len();
                                nodes.push(j);
                            }
                        }
                    }
                }
                if !trivial {
                    if let Err(i) = check_inertia(q, &nodes, &slot, &shunts, &coupling) {
                        return Err(failure(
                            i,
                            format!("failed LDLᵀ capacitance check, tolerance {REL_TOL:e}"),
                        ));
                    }
                }
            }
        }
        Ok(())
    }
}

struct Row {
    shunt: f64,
    component: usize,
    // Branch weights w_ij = -C_ij.
    edges: Edges,
}

// Bound dense storage to 2 MiB per component. Sparse PEX rows keep their
// ordered maps. Both representations visit only nonzeros in slot order.
enum Edges {
    Sparse(BTreeMap<usize, f64>),
    Dense(Box<[f64]>, usize),
}

impl Edges {
    fn len(&self) -> usize {
        match self {
            Self::Sparse(map) => map.len(),
            Self::Dense(_, degree) => *degree,
        }
    }

    fn get(&self, j: usize) -> f64 {
        match self {
            Self::Sparse(map) => map.get(&j).copied().unwrap_or(0.),
            Self::Dense(row, _) => row[j],
        }
    }

    fn set(&mut self, j: usize, value: f64) {
        match self {
            Self::Sparse(map) => {
                if value == 0. {
                    map.remove(&j);
                } else {
                    map.insert(j, value);
                }
            }
            Self::Dense(row, degree) => {
                *degree -= usize::from(row[j] != 0.);
                *degree += usize::from(value != 0.);
                row[j] = value;
            }
        }
    }

    fn visit(&self, mut f: impl FnMut(usize, f64)) {
        match self {
            Self::Sparse(map) => map.iter().for_each(|(&j, &v)| f(j, v)),
            Self::Dense(row, _) => {
                for (j, &v) in row.iter().enumerate() {
                    if v != 0. {
                        f(j, v);
                    }
                }
            }
        }
    }
}

// Nonzero fill connects all neighbours of a pivot. Only a zero fill can
// split their component. Recompute the affected totals in that rare case.
fn split_components(
    rows: &mut [Row],
    neighbours: &[(usize, f64)],
    component: usize,
    totals: &mut Vec<Sum>,
) {
    let mut stack = Vec::new();
    for &(start, _) in neighbours {
        if rows[start].component != component {
            continue;
        }
        let mut total = Sum::default();
        stack.push(start);
        while let Some(i) = stack.pop() {
            let row = &mut rows[i];
            if row.component == component {
                row.component = totals.len();
                total.add(row.shunt);
                row.edges.visit(|j, _| stack.push(j));
            }
        }
        totals.push(total);
    }
}

// Apply the roundoff allowance once, in branch coordinates. A coupling
// contributes tol * |w_ij| * (v_i - v_j)^2, exactly zero in the constant
// mode. Only shunts contribute to its allowance, including parallel stamps
// that cancel. Factoring this perturbed matrix also handles singular PSD
// blocks without adding a fresh tolerance at each pivot.
// Eliminate in minimum-degree order to limit fill on sparse PEX networks.
fn check_inertia(
    q: &Matrix,
    nodes: &[usize],
    slot: &[usize],
    shunts: &[Shunt],
    coupling: &impl Fn(usize, usize, f64) -> f64,
) -> std::result::Result<(), usize> {
    let mut rows = Vec::with_capacity(nodes.len());
    let mut order = BTreeSet::new();
    let mut total = Sum::default();
    for &i in nodes {
        let shunt = shunts[i];
        let mut row = Row {
            shunt: detmath::mul_add(REL_TOL, shunt.magnitude, shunt.signed.value()),
            component: 0,
            edges: if nodes.len() <= 512 && q.row(i).len() > nodes.len() / 8 {
                Edges::Dense(vec![0.; nodes.len()].into_boxed_slice(), 0)
            } else {
                Edges::Sparse(BTreeMap::new())
            },
        };
        total.add(row.shunt);
        for &(j, v) in q.row(i) {
            if i != j && slot[j] != usize::MAX && v != 0. {
                let w = coupling(i, j, v);
                if w != 0. {
                    row.edges.set(slot[j], w);
                }
            }
        }
        order.insert((row.edges.len(), rows.len()));
        rows.push(row);
    }
    let mut totals = vec![total];
    let mut edges = Vec::new();
    while let Some((degree, k)) = order.pop_first() {
        // 1ᵀ C 1 is the sum of the active shunts. Check it before every
        // elimination. An isolated pivot also tests its own component.
        let Row {
            shunt, component, ..
        } = rows[k];
        edges.clear();
        rows[k].edges.visit(|j, w| edges.push((j, w)));
        rows[k].edges = Edges::Sparse(BTreeMap::new());
        let total = &mut totals[component];
        if degree != 0 && total.value() < 0. {
            // Removing a much larger shunt can leave roundoff in the
            // running sum. Confirm a failure using only the surviving rows.
            *total = Sum::default();
            total.add(shunt);
            for &(_, i) in &order {
                if rows[i].component == component {
                    total.add(rows[i].shunt);
                }
            }
            if total.value() < 0. {
                return Err(nodes[k]);
            }
        }
        total.add(-shunt);
        let mut diagonal = Sum::default();
        diagonal.add(shunt);
        for &(_, weight) in &edges {
            diagonal.add(weight);
        }
        let d = diagonal.value();
        if !d.is_finite() || d < 0. || (d == 0. && degree != 0) {
            return Err(nodes[k]);
        }
        for &(i, _) in &edges {
            order.remove(&(rows[i].edges.len(), i));
            rows[i].edges.set(k, 0.);
        }
        // GTH form of the Schur update. With t = -L_ik = w_ik / d,
        // r'_i = r_i + t r_k and w'_ij = w_ij + t w_kj. Never subtract
        // a large coupling from a nearly equal diagonal to get a shunt.
        let mut split = false;
        for (index, &(i, a)) in edges.iter().enumerate() {
            let t = a / d;
            total.add(-rows[i].shunt);
            rows[i].shunt = detmath::mul_add(t, shunt, rows[i].shunt);
            total.add(rows[i].shunt);
            for &(j, b) in &edges[..index] {
                let old = rows[i].edges.get(j);
                let value = detmath::mul_add(t, b, old);
                split |= value == 0.;
                rows[i].edges.set(j, value);
                rows[j].edges.set(i, value);
            }
        }
        if split {
            split_components(&mut rows, &edges, component, &mut totals);
        }
        for &(i, _) in &edges {
            order.insert((rows[i].edges.len(), i));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse_netlist;

    #[test]
    fn capacitor_returns_require_a_fixed_voltage() -> Result<()> {
        let cards = "C65 top_c0.n1 VSUBS -1.04934f\nC66 top_c0.n1 0 2f";
        for tie in ["V1 0 ref 1\nV2 VSUBS ref 0", "R1 VSUBS 0 0"] {
            parse_netlist(&format!("{cards}\n{tie}"))?;
        }
        for tie in ["V1 VSUBS ref 0", "R1 VSUBS 0 1m", "E1 VSUBS 0 a 0 1"] {
            let msg = parse_netlist(&format!("{cards}\n{tie}"))
                .unwrap_err()
                .to_string();
            assert!(
                msg.contains("net capacitance") && msg.contains("vsubs"),
                "{msg}"
            );
        }
        Ok(())
    }

    #[test]
    fn capacitor_inertia_preserves_singular_modes_and_scales_locally() {
        // Four series arms of 4 F give 1 F between the endpoints. Eliminating
        // the interior creates fill. The exact cancellation is singular PSD.
        for scale in [1e-24, 1., 1e24] {
            for (extra, passive) in [(0., true), (1e-13, true), (1e-9, false)] {
                let mut b = CircuitBuilder::new();
                let nodes = ["a", "b", "c", "d", "e"].map(|name| b.node(name));
                for pair in nodes.windows(2) {
                    b.capacitor(pair[0], pair[1], 4. * scale);
                }
                b.capacitor(nodes[0], nodes[4], -scale * (1. + extra));
                let unrelated = b.node("unrelated");
                b.capacitor(unrelated, GROUND, 1e30);
                // A cancelled edge must not enlarge the component tolerance.
                b.capacitor(unrelated, nodes[0], scale);
                b.capacitor(nodes[0], unrelated, -scale);
                assert_eq!(b.build().is_ok(), passive, "{scale} {extra}");
            }
        }
    }

    #[test]
    fn capacitor_tolerance_uses_incident_values_before_cancellation() -> Result<()> {
        parse_netlist("C1 a 0 0.1f\nC2 a 0 0.7f\nC3 a 0 -0.8f")?;
        for (big, coupling, negative) in [("1", "1f", "-0.9p"), ("1m", "0.1f", "-0.9f")] {
            let cards = format!("Cbig x 0 {big}\nCc x a {coupling}\nCneg a 0 {negative}");
            let msg = parse_netlist(&cards).unwrap_err().to_string();
            assert!(msg.contains("node a (net capacitance"), "{msg}");
        }
        Ok(())
    }

    #[test]
    fn capacitor_series_coupling_cannot_mask_negative_shunts() -> Result<()> {
        for caps in [
            "Cbig x a 1m\nCneg a 0 -0.9f",
            "Cbig x a 1\nCneg a 0 -0.9p",
            "C1 x y 1\nC2 y a 1\nCneg a 0 -0.9p",
            "Cbig x a 1m\nCpos x 0 0.8f\nCneg a 0 -0.9f",
            "Cbig x a 1\nVref ref 0 1\nCneg ref a -0.9p",
            // Even the rounded diagonal is indistinguishable from Cbig.
            "Cbig x a 1\nCneg a 0 -0.01f",
        ] {
            let msg = parse_netlist(caps).unwrap_err().to_string();
            assert!(msg.contains("cneg") && msg.contains("LDL"), "{msg}");
        }
        // A negative row sum alone is legal. The determinant here is positive.
        parse_netlist("Cbig x a 1m\nCpos x 0 1f\nCneg a 0 -0.9f")?;
        parse_netlist("Cbig x a 1\nC1 a 0 0.1f\nC2 a 0 0.7f\nC3 a 0 -0.8f")?;
        parse_netlist("C1 x a 0.1f\nC2 a x 0.7f\nC3 x a -0.8f")?;
        Ok(())
    }

    #[test]
    fn capacitor_schur_modes_survive_large_series_couplings() -> Result<()> {
        // The initial shunt sum is positive. The series path provides
        // just under 0.5 pF to offset the negative shunt after elimination.
        let arms = "Cbig x a 1\nCxy x y 1p\nCy y 0 1p";
        parse_netlist(&format!("{arms}\nCneg a 0 -0.49p"))?;
        for caps in [
            format!("{arms}\nCneg a 0 -0.9p"),
            // No shunts. Moving each pair together excites only Cneg.
            "C1 x a 1\nC2 y b 1\nCneg a b -0.9p".into(),
        ] {
            let msg = parse_netlist(&caps).unwrap_err().to_string();
            assert!(msg.contains("LDL"), "{msg}");
        }
        Ok(())
    }

    #[test]
    fn capacitor_component_sum_survives_removal_of_large_shunts() -> Result<()> {
        // After eliminating a and b, the remaining shunts are 35 orders
        // smaller. Even the c-d arm and c's shunt alone cover d's deficit.
        parse_netlist(
            "Ca a 0 -1e-10\nCa2 a 0 2e-10\nCb b 0 1e5\nCc c 0 1e-30\nCd d 0 -2.5e-31\n\
             Cab a b 1e-10\nCbc b c 1e-30\nCcd c d 1e-30\nCde d e 1e-30",
        )?;
        Ok(())
    }

    #[test]
    fn capacitor_inertia_detects_small_negative_mode_next_to_large_shunt() {
        // All diagonals are positive, but a = b = 1 with x = 0 has negative energy.
        let cards = "Cbig x 0 1\nCc x a 0.1f\nCab a b 10f\nCa a 0 -1f\nCb b 0 -1f";
        let msg = parse_netlist(cards).unwrap_err().to_string();
        assert!(msg.contains("LDL"), "{msg}");
    }

    #[test]
    fn signed_capacitance_disables_high_frequency_shortcut_on_restamp() -> Result<()> {
        let builder = |c| {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            b.capacitor(a, GROUND, 2e-12);
            b.capacitor(a, GROUND, c);
            b
        };
        let positive = builder(1e-12).build()?;
        assert!(positive.high_frequency_nodes().is_some());
        let signed = builder(-1e-12).restamp(positive)?;
        assert!(signed.high_frequency_nodes().is_none());
        let positive = builder(1e-12).restamp(signed)?;
        assert!(positive.high_frequency_nodes().is_some());
        Ok(())
    }

    #[test]
    fn capacitor_cannot_borrow_diode_diffusion_charge() {
        let cards = ".options gmin=1e-6\n.model dtest d(tt=1u)\nD1 a 0 dtest\nCneg a 0 -0.5p";
        let msg = parse_netlist(cards).unwrap_err().to_string();
        assert!(msg.contains("net capacitance"), "{msg}");
    }

    #[test]
    fn capacitor_zero_diagonal_with_coupling_is_indefinite() {
        for shunt in ["1f", "2f"] {
            let cards = format!("Cab a b -1f\nCa a 0 1f\nCb b 0 {shunt}");
            assert!(parse_netlist(&cards)
                .unwrap_err()
                .to_string()
                .contains("LDL"));
        }
    }

    #[test]
    fn capacitor_ic_and_restamp_use_the_signed_value() -> Result<()> {
        let builder = |negative| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            b.capacitor_ic(a, GROUND, negative, 0.5)?;
            b.capacitor(a, GROUND, 2.);
            Ok(b)
        };
        let circuit = builder(-1.)?.build()?;
        assert_eq!(circuit.charges(&circuit.initial())?, [0.5]);
        assert!(builder(-3.)?.restamp(circuit).is_err());
        Ok(())
    }

    #[test]
    fn capacitor_cannot_borrow_bias_dependent_mos_charge() {
        let cards = ".model nch nmos level=1 tox=10n\nM1 d a 0 0 nch w=100u l=1u\nC1 a 0 -1f";
        let msg = parse_netlist(cards).unwrap_err().to_string();
        assert!(msg.contains("net capacitance"), "{msg}");
    }
}
