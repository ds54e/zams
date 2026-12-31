//! Sparse affine coordinates for independent ideal voltage laws.
//! Each nonzero row of P has one unit entry. Branch currents belonging to
//! these laws disappear together with their KVL equations. All other MNA
//! coordinates, including inductor currents, pass through unchanged.
use super::{circuit_components::Components, Circuit, DcTerms, Matrix};
use crate::{error, Result};

#[derive(Debug)]
struct Edge {
    child: usize,
    parent: usize,
    branch: usize,
    // Coefficient of the child voltage in the original KVL.
    sign: f64,
}

#[derive(Debug)]
pub(super) struct VoltageForest {
    pub(super) column: Vec<Option<usize>>,
    pub(super) offset: Vec<f64>,
    pub(super) dim: usize,
    sweep: Vec<Edge>,
}

impl VoltageForest {
    pub(super) fn new(c: &Circuit, t: f64, terms: DcTerms) -> Result<Self> {
        let n = c.core.init.len();
        let mut graph = vec![vec![]; n + 1];
        let mut branch = vec![false; n];
        let mut sets = Components::new(n + 1);
        // KVL is stored in CSR row order. A current used as a control is
        // not an incidence column and must stay in the algebraic block.
        // A bare branch occurs once each in terminal KCL, KVL and the
        // source RHS. Count all stamp kinds, including zero-valued controls.
        let mut uses = vec![0usize; n];
        c.visit_connections(|_, pins| {
            for pin in pins {
                if pin.0 < n && c.core.current_rows[pin.0] {
                    uses[pin.0] += 1;
                }
            }
        });
        for (law, index) in c.startup_voltage_sources() {
            // A branch-current IC replaces this KVL with a current
            // equation until release. It imposes no voltage edge.
            if terms.clamp_ic && c.dc_clamps().contains(&law.row) {
                continue;
            }
            let row = law.row.0;
            let (_, _, p, m, _) = c.core.linear_branches[law.voltage_term];
            let (a, b) = (p.0.min(n), m.0.min(n));
            if sets.root(a) == sets.root(b) {
                return Err(error(format!(
                    "ideal voltage source cycle at branch row {row}"
                )));
            }
            sets.join(a, b);
            if uses[row] != 3 {
                continue;
            }
            let mut value = c.source_value(terms, index, t, false);
            if let Some(i) = c.transition_index(law.row) {
                value += c.transitions[i].value(t);
            }
            if !value.is_finite() {
                return Err(error(format!("non-finite source at branch row {row}")));
            }
            branch[row] = true;
            graph[a].push((b, row, -1., value));
            graph[b].push((a, row, 1., value));
        }
        // Root the supply tree at the implicit ground sentinel. Each
        // remaining tree starts at its lowest numbered node.
        let mut column = vec![None; n + 1];
        let mut offset = vec![0.; n + 1];
        let mut sweep = Vec::new();
        let mut dim = 0;
        branch.push(false);
        let mut queue = Vec::new();
        for root in std::iter::once(n).chain(0..n) {
            if branch[root] {
                continue;
            }
            if root < n {
                column[root] = Some(dim);
                dim += 1;
            }
            branch[root] = true;
            queue.clear();
            queue.push(root);
            let mut cursor = 0;
            while cursor < queue.len() {
                let parent = queue[cursor];
                cursor += 1;
                for &(child, row, sign, value) in graph[parent].iter().rev() {
                    if branch[child] {
                        continue;
                    }
                    branch[child] = true;
                    column[child] = column[parent];
                    offset[child] = offset[parent] + sign * value;
                    sweep.push(Edge {
                        child,
                        parent,
                        branch: row,
                        sign,
                    });
                    queue.push(child);
                }
            }
        }
        column.pop();
        offset.pop();
        // Reverse breadth-first traversal restores ascending branch order
        // among siblings and visits every child before its parent.
        sweep.reverse();
        Ok(Self {
            column,
            offset,
            dim,
            sweep,
        })
    }

    /// Accumulate the child KCL into its parent. The callback receives
    /// the oriented source-current increment cancelling the subtree sum.
    pub(super) fn bottom_up(&self, flow: &mut [f64], mut current: impl FnMut(usize, f64)) {
        for edge in &self.sweep {
            let sum = flow[edge.child];
            current(edge.branch, -edge.sign * sum);
            if edge.parent < flow.len() {
                flow[edge.parent] += sum;
            }
        }
    }

    fn project(&self, a: &Matrix) -> Matrix {
        assert_eq!(a.dim(), self.column.len());
        let mut out = Matrix::new(self.dim);
        for (i, &row) in self.column.iter().enumerate() {
            if let Some(r) = row {
                for &(j, value) in a.row(i) {
                    if let Some(s) = self.column[j] {
                        out.add(r, s, value);
                    }
                }
            }
        }
        out.freeze();
        out
    }

    pub(super) fn project_jacobian(&self, j: &Matrix) -> Matrix {
        self.project(j)
    }

    pub(super) fn project_cap(&self, c: &Matrix) -> Matrix {
        self.project(c)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse_netlist;

    #[test]
    fn reversed_grounded_supply_and_parallel_decoupling() -> Result<()> {
        let c = parse_netlist(
            "V1 0 lo -1\nV2 hi lo 0.8\nC1 hi 0 1p\nC2 hi 0 2p\nR1 x hi 2\nC3 x lo 4p",
        )?;
        let f = VoltageForest::new(&c, 0., DcTerms::CLEAN)?;
        let [lo, hi, x] = ["lo", "hi", "x"].map(|s| c.node(s).unwrap().0);
        assert_eq!(f.dim, 1);
        assert_eq!(
            (f.column[lo], f.column[hi], f.column[x]),
            (None, None, Some(0))
        );
        assert_eq!((f.offset[lo], f.offset[hi]), (1., 1.8));
        let (j, q) = c.jacobians(0., &f.offset)?;
        assert_eq!(f.project_jacobian(&j).row(0), &[(0, 0.5)]);
        assert_eq!(f.project_cap(&q).row(0), &[(0, 4e-12)]);
        Ok(())
    }

    #[test]
    fn floating_tree_has_one_coordinate_and_oriented_currents() -> Result<()> {
        let c = parse_netlist("V1 a b 2\nV2 d b 3\nV3 b e 4\nR1 e 0 4\nC1 d a 2p\nC2 b 0 1p")?;
        let f = VoltageForest::new(&c, 0., DcTerms::CLEAN)?;
        let [a, b, d, e] = ["a", "b", "d", "e"].map(|s| c.node(s).unwrap().0);
        assert_eq!(f.dim, 1);
        let v = |i: usize| f.offset[i] + 7. * f64::from(f.column[i].is_some());
        assert_eq!([v(a) - v(b), v(d) - v(b), v(b) - v(e)], [2., 3., 4.]);
        let (j, q) = c.jacobians(0., &f.offset)?;
        assert_eq!(f.project_jacobian(&j).get(0, 0), 0.25);
        assert!((f.project_cap(&q).get(0, 0) - 1e-12).abs() < 1e-26);
        let mut flow = vec![0.; f.column.len()];
        flow[d] = 2.;
        flow[e] = 3.;
        let mut currents = vec![0.; flow.len()];
        f.bottom_up(&mut flow, |i, value| currents[i] = value);
        assert_eq!(flow[a], 5.);
        assert_eq!(
            c.core
                .kvl
                .iter()
                .map(|k| currents[k.row.0])
                .collect::<Vec<_>>(),
            [5., -2., 3.]
        );
        Ok(())
    }

    #[test]
    fn held_source_current_breaks_a_cycle_only_during_initialization() -> Result<()> {
        use crate::{linear::Backend, CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.voltage(out, GROUND, Source::Dc(0.));
        let held = b.voltage(out, GROUND, Source::Dc(1.));
        b.spice_ic(held, 0.);
        let mut c = b.build()?;
        let x = c.initial_dc(&c.initial(), true, &Backend::Auto)?;
        assert_eq!(x[out.0], 0.);
        assert_eq!(c.dc_stats().clean_warning, None);
        assert!(VoltageForest::new(&c, 0., DcTerms::CLEAN).is_err());
        Ok(())
    }

    #[test]
    fn parallel_and_longer_voltage_cycles_are_diagnosed() -> Result<()> {
        for deck in ["V1 a 0 1\nV2 0 a -1", "V1 a b 1\nV2 b c 2\nV3 a c 3"] {
            let c = parse_netlist(deck)?;
            assert!(VoltageForest::new(&c, 0., DcTerms::CLEAN)
                .unwrap_err()
                .to_string()
                .contains("cycle"));
        }
        Ok(())
    }
}
