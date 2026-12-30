//! Startup of passive components without a conductive reference.
//! The membership lists are the columns of P. Only capacitor cuts between
//! columns (or to an external potential) survive multiplication by P^T.
use super::{
    circuit_components::{Components, Stamp},
    voltage, Backend, Circuit, DcTerms, Node, GROUND,
};
use crate::{error, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// A caller must choose the reference law for the current analysis.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum FloatPolicy {
    StrictConductive,
    PassiveChargeClosure,
}

impl FloatPolicy {
    pub fn ac(grid: &[f64]) -> Self {
        if !grid.is_empty() && grid.iter().all(|&f| f > 0. && f.is_finite()) {
            Self::PassiveChargeClosure
        } else {
            Self::StrictConductive
        }
    }
}

#[derive(Debug)]
pub(super) struct Component {
    pub(super) nodes: Vec<Node>,
    // Oriented from this component towards the other plate.
    pub(super) cuts: Vec<(Node, Node, f64)>,
    q0: f64,
}

#[derive(Debug)]
pub(super) struct Closure {
    pub(super) components: Vec<Component>,
    factor: Vec<Pivot>,
}

#[derive(Debug)]
struct Pivot {
    index: usize,
    d: f64,
    column: Vec<(usize, f64)>,
}

impl Closure {
    // Symmetric elimination in component coordinates. For a signed matrix
    // pivot on the largest remaining diagonal and certify every D entry.
    // The positive grounded Laplacian already has a graph certificate.
    fn factor(
        mut rows: Vec<BTreeMap<usize, f64>>,
        mut scale: Vec<f64>,
        signed: bool,
    ) -> Result<Vec<Pivot>> {
        let mut order: Vec<_> = (0..rows.len()).collect();
        let mut factor = Vec::with_capacity(order.len());
        for k in 0..order.len() {
            if signed {
                let mut best = k;
                for i in k + 1..order.len() {
                    if rows[order[i]][&order[i]] > rows[order[best]][&order[best]] {
                        best = i;
                    }
                }
                order.swap(k, best);
            }
            let index = order[k];
            let mut row = std::mem::take(&mut rows[index]);
            let d = row.remove(&index).unwrap();
            let floor = if signed {
                64. * f64::EPSILON * scale[index]
            } else {
                0.
            };
            if !d.is_finite() || d <= floor {
                return Err(error("singular or indefinite projected island capacitance"));
            }
            let mut column = Vec::with_capacity(row.len());
            for (&i, &a) in &row {
                rows[i].remove(&index);
                let l = a / d;
                column.push((i, l));
                for (&j, &b) in row.range(i..) {
                    let v = l * b;
                    *rows[i].entry(j).or_default() -= v;
                    if i == j {
                        // Include diagonal Schur updates in the cancellation bound.
                        scale[i] += v.abs();
                    } else {
                        *rows[j].entry(i).or_default() -= v;
                    }
                }
            }
            factor.push(Pivot { index, d, column });
        }
        Ok(factor)
    }

    fn project(&self, x: &mut [f64]) -> Result<()> {
        // Clear all island coordinates before sampling the external plates.
        for group in &self.components {
            for node in &group.nodes {
                x[node.0] = 0.;
            }
        }
        let mut v: Vec<_> = self
            .components
            .iter()
            .map(|group| {
                group
                    .cuts
                    .iter()
                    .fold(group.q0, |q, &(_, n, c)| q + c * voltage(x, n))
            })
            .collect();
        for p in &self.factor {
            for &(i, l) in &p.column {
                v[i] -= l * v[p.index];
            }
            v[p.index] /= p.d;
        }
        for p in self.factor.iter().rev() {
            for &(i, l) in &p.column {
                v[p.index] -= l * v[i];
            }
            for node in &self.components[p.index].nodes {
                x[node.0] = v[p.index];
            }
        }
        self.check(x)
    }

    fn check(&self, x: &[f64]) -> Result<()> {
        for group in &self.components {
            let mut residual = -group.q0;
            let mut scale = group.q0.abs();
            for &(p, n, c) in &group.cuts {
                let (a, b) = (x[p.0], voltage(x, n));
                residual += c * (a - b);
                scale += c.abs() * (1. + a.abs() + b.abs());
            }
            // Scale by incident charge at a one-volt floor, so even a
            // sub-fF island is checked independently of global chgtol.
            if !residual.is_finite() || !scale.is_finite() || residual.abs() > 1e-8 * scale {
                return Err(error(format!(
                    "island charge residual {residual:e} C at row {}",
                    group.nodes[0].0
                )));
            }
        }
        Ok(())
    }
}

impl Circuit {
    /// Bind a plan on this analysis worker only. All other analyses start
    /// strict. A veto leaves the ordinary DC solver and its witnesses intact.
    pub fn plan_floats(&mut self, policy: FloatPolicy, probes: &[Node]) -> Result<()> {
        self.star_mesh = None;
        self.charge_closure = None;
        match policy {
            FloatPolicy::StrictConductive => Ok(()),
            FloatPolicy::PassiveChargeClosure => {
                self.charge_closure = self.passive_closure(probes)?.map(Arc::new);
                Ok(())
            }
        }
    }

    pub fn charge_closure_note(&self) -> Option<String> {
        let groups = &self.charge_closure.as_ref()?.components;
        let name = self.diagnostic_row_name(groups[0].nodes[0].0);
        Some(format!("passive charge closure at {name} ({} floating component(s), Q_0 = 0, artificial shunt 0.0 S)", groups.len()))
    }

    fn passive_closure(&self, probes: &[Node]) -> Result<Option<Closure>> {
        let core = &self.core;
        let dim = core.init.len();
        let mut sets = Components::new(0);
        self.dc_voltage_components(false, None, &mut sets);
        let reference = sets.root(dim);
        let mut nodes: Vec<_> = core
            .names
            .values()
            .chain(&core.private_nodes)
            .copied()
            .filter(|n| sets.root(n.0) != reference)
            .collect();
        if nodes.is_empty() {
            return Ok(None);
        }
        nodes.sort_unstable();
        nodes.dedup();
        let mut index = vec![None; dim + 1];
        let mut ids = BTreeMap::new();
        let mut components = Vec::new();
        for node in nodes {
            let i = *ids.entry(sets.root(node.0)).or_insert_with(|| {
                components.push(Component {
                    nodes: vec![],
                    cuts: vec![],
                    q0: 0.,
                });
                components.len() - 1
            });
            index[node.0] = Some(i);
            components[i].nodes.push(node);
        }
        let component = |n: Node| index[n.0.min(dim)];
        let touches = |n: &Node| component(*n).is_some();
        // The ordinary transient startup can clamp .ic even on a floating
        // component. Leave its specified charge to that solve.
        if core.ic_nodes.iter().any(touches)
            || probes.iter().any(touches)
            || core.nodeset.iter().any(|(n, _)| touches(n))
            || core
                .capacitor_ic
                .iter()
                .any(|ic| touches(&ic.p) || touches(&ic.n))
        {
            return Ok(None);
        }
        // Consume each physical stamp once. A promoted resistor contributes
        // terminal KCL and Vp - Vn - R I = 0. A CCCS can reuse its current row.
        let mut resistors = BTreeMap::<_, usize>::new();
        let mut expect = |p, n, a, b, gain: f64| {
            *resistors.entry((p, n, a, b, gain.to_bits())).or_default() += 1;
        };
        let mut series = BTreeSet::new();
        for (i, &(p, n, r)) in core.resistors.iter().enumerate() {
            if touches(&p) || touches(&n) {
                if r < 0. || component(p) != component(n) {
                    return Ok(None);
                }
                if let Some(&row) = core.resistor_branches.get(&i) {
                    series.insert(row);
                    expect(p, n, row, GROUND, 1.);
                    expect(row, GROUND, p, n, 1.);
                    expect(row, GROUND, row, GROUND, -r);
                } else {
                    expect(p, n, p, n, r.recip());
                }
            }
        }
        let mut veto = probes.iter().any(|p| series.contains(p));
        self.visit_connections(|stamp, pins| {
            if !pins.iter().any(|p| touches(p) || series.contains(p)) {
                return;
            }
            match stamp {
                Stamp::Capacitor => veto |= pins.iter().any(|p| series.contains(p)),
                Stamp::Linear(i) => {
                    let (p, n, a, b, gain) = core.linear_branches[i];
                    let key = (p, n, a, b, gain.to_bits());
                    if let Some(count) = resistors.get_mut(&key).filter(|n| **n > 0) {
                        *count -= 1;
                    } else {
                        veto = true;
                    }
                }
                Stamp::Source(_) | Stamp::Other => veto = true,
            }
        });
        if veto || resistors.values().any(|&count| count != 0) {
            return Ok(None);
        }
        let external = components.len();
        let mut graph = Components::new(external + 1);
        let mut rows = vec![BTreeMap::new(); external];
        let mut incident = vec![0.; external];
        let mut signed = false;
        for &(p, n, c) in &core.capacitors {
            let (i, j) = (
                component(p).unwrap_or(external),
                component(n).unwrap_or(external),
            );
            if i == j || c == 0. {
                continue;
            }
            signed |= c < 0.;
            graph.join(i, j);
            for (i, j, p, n) in [(i, j, p, n), (j, i, n, p)] {
                if i != external {
                    components[i].cuts.push((p, n, c));
                    // Measure the cut before parallel signed terms cancel.
                    incident[i] += c.abs();
                    *rows[i].entry(i).or_default() += c;
                    if j != external {
                        *rows[i].entry(j).or_default() -= c;
                    }
                }
            }
        }
        // A pure floating C network still has an unconstrained common mode.
        let ground = graph.root(external);
        if (0..external).any(|i| graph.root(i) != ground) {
            return Ok(None);
        }
        let factor = Closure::factor(rows, incident, signed)?;
        Ok(Some(Closure { components, factor }))
    }

    pub(crate) fn check_island_charge(&self, x: &[f64]) -> Result<()> {
        if let Some(plan) = &self.charge_closure {
            plan.check(x)?;
        }
        Ok(())
    }

    // One redundant KCL per R component is temporarily replaced by a
    // coordinate constraint. No DC branch connects these blocks to E, so
    // this solves exactly the original external equations. Restore the
    // actual IC list even when the external solve fails.
    pub(super) fn with_charge_closure(
        &mut self,
        mut terms: DcTerms,
        solve: impl FnOnce(&mut Self, DcTerms) -> Result<Vec<f64>>,
    ) -> Result<Vec<f64>> {
        let Some(plan) = self.charge_closure.clone() else {
            return solve(self, terms);
        };
        let mut held = if terms.clamp_ic {
            self.dc_clamps().to_vec()
        } else {
            vec![]
        };
        held.extend(plan.components.iter().map(|g| g.nodes[0]));
        let previous = self.active_clamps.replace(held.into());
        terms.clamp_ic = true;
        let result = solve(self, terms);
        self.active_clamps = previous;
        let mut x = result?;
        plan.project(&mut x)?;
        Ok(x)
    }

    /// Positive-frequency bias uses DC source values, independent of the
    /// transient waveform at zero and of transient-only IC constraints.
    pub fn ac_bias(&mut self, backend: &Backend) -> Result<Vec<f64>> {
        let terms = DcTerms {
            cold_init: true,
            ..DcTerms::CLEAN
        };
        self.with_charge_closure(terms, |c, t| c.settle_bias(0., None, backend, t, None))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, CircuitBuilder, Config, Simulator};

    #[test]
    fn projected_bias_and_released_resistor_dynamics() -> Result<()> {
        let mut c = parse_netlist(
            "V1 in 0 PWL(0 1 1n 2)\nC1 in a 2p\nR1 a b 1k\nC2 b x 2p\nC3 x 0 1p\nC4 a b 7p",
        )?;
        let [a, b, x] = ["a", "b", "x"].map(|s| c.node(s).unwrap().0);
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        assert!(c.dc(0., &Backend::Auto).is_err());
        let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
        assert_eq!(sim.x[a], sim.x[b]);
        assert!((sim.x[a] - 0.75).abs() < 1e-14);
        assert!((sim.x[x] - 0.5).abs() < 1e-14);
        assert!(sim.circuit.dc_clamps().is_empty());
        while sim.time < 1e-9 {
            sim.step(1e-9)?;
        }
        assert!((sim.x[a] - sim.x[b]).abs() > 0.01);
        assert!(sim.circuit.dc(0., &Backend::Auto).is_err());
        Ok(())
    }

    #[test]
    fn capacitance_certificate_includes_signed_pivots_and_ground_reachability() -> Result<()> {
        let mut c = parse_netlist("C1 x y 1p\nC2 y z 1p")?;
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        assert!(c.charge_closure.is_none());
        let matrix = |a, b| {
            vec![
                BTreeMap::from([(0, a), (1, -1.)]),
                BTreeMap::from([(0, -1.), (1, b)]),
            ]
        };
        assert_eq!(Closure::factor(matrix(1., 3.), vec![1., 3.], true)?[0].index, 1);
        assert!(Closure::factor(matrix(1., 1.), vec![1., 1.], true).is_err());
        assert!(Closure::factor(matrix(0.5, 1.), vec![1.5, 1.], true).is_err());
        let mut signed = parse_netlist("V1 in 0 1\nC1 x in -1p\nC2 x 0 3p")?;
        signed.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        assert!(
            (signed.ac_bias(&Backend::Sparse)?[signed.node("x").unwrap().0] + 0.5).abs() < 1e-14
        );
        Ok(())
    }

    #[test]
    fn signed_pivots_reject_cancellation_on_one_and_two_islands() -> Result<()> {
        // The signed shunt on x is positive by only a few ulps. With y
        // present its larger diagonal pivots first, leaving x in the Schur block.
        for extra in ["", "C3 x y 1e-28\nC4 y 0 1e-28"] {
            let mut c = parse_netlist(&format!(
                "V1 in 0 1\nC1 x in 1e-13\nC2 x 0 -9.999999999999995e-14\n{extra}"
            ))?;
            let err = c
                .plan_floats(FloatPolicy::PassiveChargeClosure, &[])
                .unwrap_err();
            assert!(err.to_string().contains("projected island capacitance"));
            assert!(c.charge_closure.is_none());
        }
        // A much smaller, well-resolved signed cut must still pass.
        let mut c = parse_netlist("V1 in 0 1\nC1 x in -1e-30\nC2 x 0 3e-30")?;
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        assert!(c.charge_closure.is_some());
        Ok(())
    }

    #[test]
    fn cccs_sensing_a_promoted_resistor_vetoes_closure() -> Result<()> {
        for output in [None, Some("0"), Some("z")] {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let z = b.node("z");
            b.stamp_series_resistor(a, z, 1e-7, 1e-6);
            b.capacitor(a, GROUND, 1e-12);
            if let Some(name) = output {
                // Include an exact duplicate of the resistor's terminal KCL.
                let n = b.node(name);
                b.vccs(a, n, b.resistor_branches[&0], GROUND, 1.);
            }
            let mut c = b.build()?;
            c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
            assert_eq!(c.charge_closure.is_some(), output.is_none());
        }
        Ok(())
    }

    #[test]
    fn vetoes_cover_the_whole_component_and_zero_valued_controls() -> Result<()> {
        for extra in [
            "I1 b 0 0",
            "G1 in 0 b in 0",
            "E1 out 0 b in 0",
            "V2 b y 0",
            ".nodeset v(b)=0",
            "D1 b y is=1e-13 vt=0.026",
        ] {
            let mut c = parse_netlist(&format!("V1 in 0 1\nC1 a in 2p\nR1 a b 1k\n{extra}"))?;
            c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
            assert!(c.charge_closure.is_none(), "{extra}");
        }
        let mut held = parse_netlist("V1 in 0 1\nC1 a in 2p\nR1 a b 1k\n.ic v(b)=0")?;
        held.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        assert!(held.charge_closure.is_none());
        let b = held.node("b").unwrap();
        let sim = Simulator::new(held, Config::default(), vec![], true)?;
        assert_eq!(sim.voltage(b), 0.);
        let mut c = parse_netlist("V1 in 0 1\nC1 a in 2p\nR1 a b 1k")?;
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[c.node("b").unwrap()])?;
        assert!(c.charge_closure.is_none());
        assert_eq!(FloatPolicy::ac(&[0., 1.]), FloatPolicy::StrictConductive);
        Ok(())
    }

    #[test]
    fn conserved_charge_offsets_do_not_drive_the_external_waveform() -> Result<()> {
        let c = parse_netlist(
            "V1 in 0 PWL(0 1 1n 2 2n 1)\nR1 in out 1k\nC1 out a 2p\nR2 a b 2k\nC2 b 0 1p\nC3 out 0 1p",
        )?;
        let [a, b, out] = ["a", "b", "out"].map(|s| c.node(s).unwrap().0);
        let run = |q0, workers| -> Result<Vec<[f64; 3]>> {
            let mut worker = c.worker_clone()?;
            worker.plan_floats(FloatPolicy::PassiveChargeClosure, &[Node(out)])?;
            let plan = Arc::get_mut(worker.charge_closure.as_mut().unwrap()).unwrap();
            plan.components[0].q0 = q0;
            let cfg = Config {
                osdi_workers: workers,
                adaptive: false,
                initial_step: 2e-11,
                max_step: 2e-11,
                ..Config::default()
            };
            let mut s = Simulator::new(worker, cfg, vec![], true)?;
            let mut trace = Vec::new();
            for _ in 0..96 {
                trace.push([s.x[out], s.x[a], s.x[b]]);
                let charge = 2e-12 * (s.x[a] - s.x[out]) + 1e-12 * s.x[b];
                assert!((charge - q0).abs() < 1e-23);
                s.step(2e-9)?;
            }
            Ok(trace)
        };
        let reference = run(0., 1)?;
        for workers in [4, 8] {
            let actual = run(0., workers)?;
            for (p, q) in actual.iter().zip(&reference) {
                assert_eq!(p.map(f64::to_bits), q.map(f64::to_bits));
            }
        }
        for q in [-1.5e-12, 3e-12] {
            for (p, r) in run(q, 1)?.iter().zip(&reference) {
                assert!((p[0] - r[0]).abs() < 1e-11);
                for i in [1, 2] {
                    assert!((p[i] - r[i] - q / 3e-12).abs() < 1e-11);
                }
            }
        }
        Ok(())
    }
}
