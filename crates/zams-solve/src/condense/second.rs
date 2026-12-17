//! Sparse block elimination on the first Schur complement. The independent
//! interiors share only separator rows. Compile their LU updates directly
//! against CSC slots, appending slots only for actual directed fill.
use super::*;
use std::collections::BTreeMap;
use std::ops::Range;

// Bound the outer product at each local pivot to sixteen updates.
const MAX_FRONT: usize = 4;
const MIN_REDUCED_ROWS: usize = 512;

#[derive(Debug)]
struct Pivot {
    row: usize,
    diagonal: usize,
    lower: Range<usize>,
    upper: Range<usize>,
    targets: usize,
}

#[derive(Debug)]
pub(super) struct Plan {
    pivots: Vec<Pivot>,
    // (neighbor, factor slot) in ascending neighbor order.
    edges: Vec<(usize, usize)>,
    targets: Vec<usize>,
    slots: usize,
    kept: Vec<usize>,
    sources: Vec<usize>,
    matrix: Matrix,
    symbolic: ReducedPlan,
}

// Grow each block from a low-degree seed. The frontier includes every
// neighbor of the prefix in either triangle, hence also every possible
// fill neighbor of its last pivot. Freeze the final frontier as separator.
fn blocks(a: &Matrix, pattern: &CscPattern, mut eligible: Vec<bool>) -> Vec<Vec<usize>> {
    let mut neighbors = vec![Vec::new(); a.dim()];
    for (i, adj) in neighbors.iter_mut().enumerate() {
        let col = &pattern.row_idx[pattern.col_ptr[i]..pattern.col_ptr[i + 1]];
        if !eligible[i]
            || a.row(i).len() > MAX_FRONT + 1
            || col.len() > MAX_FRONT + 1
            || col.binary_search(&i).is_err()
        {
            eligible[i] = false;
            continue;
        }
        adj.extend(
            a.row(i)
                .iter()
                .map(|e| e.0)
                .chain(col.iter().copied())
                .filter(|&j| j != i),
        );
        adj.sort_unstable();
        adj.dedup();
        eligible[i] = adj.len() <= MAX_FRONT;
    }

    let mut groups = Vec::new();
    for degree in 0..=MAX_FRONT {
        for seed in 0..a.dim() {
            if !eligible[seed] || neighbors[seed].len() != degree {
                continue;
            }
            let mut group = vec![seed];
            eligible[seed] = false;
            let mut front = neighbors[seed].clone();
            while group.len() < MAX_INTERIOR {
                let next = front
                    .iter()
                    .copied()
                    .filter(|&j| eligible[j])
                    .map(|j| {
                        let mut size = front.len() - 1;
                        for i in &neighbors[j] {
                            if !front.contains(i) && !group.contains(i) {
                                size += 1;
                            }
                        }
                        (size, j)
                    })
                    .min();
                let Some((0..=MAX_FRONT, j)) = next else {
                    break;
                };
                eligible[j] = false;
                group.push(j);
                front.retain(|&i| i != j);
                for &i in &neighbors[j] {
                    if !group.contains(&i) && !front.contains(&i) {
                        front.push(i);
                    }
                }
            }
            // Leave a representative for the global rank check even on
            // disconnected islands.
            if front.is_empty() {
                group.pop();
            }
            for i in front {
                eligible[i] = false;
            }
            if !group.is_empty() {
                groups.push(group);
            }
        }
    }
    groups
}

impl Plan {
    pub(super) fn build(circuit: &Circuit, first: &super::Plan) -> Option<Self> {
        let a = &first.matrix;
        if a.dim() < MIN_REDUCED_ROWS {
            return None;
        }
        let core = &circuit.core;
        let mut eligible = vec![false; core.current_rows.len()];
        for &i in &core.dc_voltage_rows {
            eligible[i] = !core.current_rows[i];
        }
        for layout in core.layouts.iter() {
            for i in layout.internal_rows().chain(layout.absolute_storage_rows()) {
                eligible[i] = false;
            }
            if circuit.tral.is_some() {
                for &i in layout.rows() {
                    eligible[i] = false;
                }
            }
        }
        for &node in &core.ic_nodes {
            if node != GROUND {
                eligible[node.0] = false;
            }
        }
        for ic in &core.capacitor_ic {
            for node in [ic.p, ic.n] {
                if node != GROUND {
                    eligible[node.0] = false;
                }
            }
        }
        // Keep voltage constraints together with their branch currents.
        // A unit KVL coefficient can dwarf the conductance pivot.
        for (r, &i) in first.kept.iter().enumerate() {
            if core.current_rows[i] {
                for &(j, _) in a.row(r) {
                    eligible[first.kept[j]] = false;
                }
            }
        }
        let eligible = first.kept.iter().map(|&i| eligible[i]).collect();
        Self::compile(a, first.symbolic.slots(), eligible)
    }

    fn compile(a: &Matrix, full: (&CscPattern, &[usize]), eligible: Vec<bool>) -> Option<Self> {
        let (pattern, original) = full;
        let groups = blocks(a, pattern, eligible);
        let count: usize = groups.iter().map(Vec::len).sum();
        // The additional gather and residual pass need a substantial cut.
        if count < a.dim().div_ceil(4) {
            return None;
        }
        let mut rows: Vec<BTreeMap<_, _>> = (0..a.dim())
            .map(|i| {
                a.row_slots(i)
                    .map(|s| (a.column_at(s), original[s]))
                    .collect()
            })
            .collect();
        let mut pivots = Vec::with_capacity(count);
        let mut edges = Vec::new();
        let mut targets = Vec::new();
        let mut slots = a.nnz();
        let mut eliminated = vec![false; a.dim()];
        for group in groups {
            // A block's incoming fill can only come from its own earlier
            // pivots. Track those column neighbors locally.
            let mut front = Vec::new();
            for k in group {
                eliminated[k] = true;
                front.extend_from_slice(
                    &pattern.row_idx[pattern.col_ptr[k]..pattern.col_ptr[k + 1]],
                );
                front.extend(rows[k].keys().copied());
                front.retain(|&i| !eliminated[i]);
                front.sort_unstable();
                front.dedup();
                debug_assert!(front.len() <= MAX_FRONT);
                let start = edges.len();
                edges.extend(front.iter().filter_map(|&i| Some((i, *rows[i].get(&k)?))));
                let lower = start..edges.len();
                edges.extend(front.iter().filter_map(|&j| Some((j, *rows[k].get(&j)?))));
                let upper = lower.end..edges.len();
                let first = targets.len();
                for &(i, _) in &edges[lower.clone()] {
                    for &(j, _) in &edges[upper.clone()] {
                        targets.push(*rows[i].entry(j).or_insert_with(|| {
                            slots += 1;
                            slots - 1
                        }));
                    }
                }
                pivots.push(Pivot {
                    row: k,
                    diagonal: rows[k][&k],
                    lower,
                    upper,
                    targets: first,
                });
            }
        }
        let kept: Vec<_> = (0..a.dim()).filter(|&i| !eliminated[i]).collect();
        let mut index = vec![0; a.dim()];
        for (r, &i) in kept.iter().enumerate() {
            index[i] = r;
        }
        let mut matrix = Matrix::new(kept.len());
        let mut src = Vec::new();
        for (r, &i) in kept.iter().enumerate() {
            for (&j, &slot) in &rows[i] {
                if !eliminated[j] {
                    matrix.add(r, index[j], 1.);
                    src.push(slot);
                }
            }
        }
        matrix.freeze();
        if matrix.nnz() >= a.nnz() {
            return None;
        }
        let symbolic = ReducedPlan::analyze(&matrix).ok()?;
        let mut sources = vec![0; matrix.nnz()];
        for (&s, slot) in symbolic.slots().1.iter().zip(src) {
            sources[s] = slot;
        }
        Some(Self {
            pivots,
            edges,
            targets,
            slots,
            kept,
            sources,
            matrix,
            symbolic,
        })
    }
}

#[derive(Debug)]
pub(super) struct State {
    factors: Vec<f64>,
    scales: Vec<f64>,
    values: Vec<f64>,
    rhs: Vec<f64>,
    solution: Vec<f64>,
    lu: ReducedLu,
}

impl State {
    pub(super) fn new(plan: &Plan, workers: usize) -> Result<Self> {
        Ok(Self {
            factors: vec![0.; plan.slots],
            scales: vec![0.; plan.slots],
            values: vec![0.; plan.sources.len()],
            rhs: vec![0.; plan.kept.len()],
            solution: Vec::with_capacity(plan.kept.len()),
            lu: ReducedLu::new(&plan.matrix, &plan.symbolic, workers)?,
        })
    }

    pub(super) fn reset(&mut self) {
        self.lu.reset();
    }

    pub(super) fn active(&self) -> bool {
        self.lu.valid
    }

    pub(super) fn matches_chord(&mut self, k: f64) -> bool {
        self.lu.matches_chord(k, &self.values)
    }

    fn factor(&mut self, plan: &Plan, values: &[f64], cancelled: &[f64]) -> Result<()> {
        let x = &mut self.factors;
        let scale = &mut self.scales;
        x[..values.len()].copy_from_slice(values);
        x[values.len()..].fill(0.);
        for ((dst, v), &bound) in scale.iter_mut().zip(values).zip(cancelled) {
            *dst = v.abs().max(bound);
        }
        scale[values.len()..].fill(0.);
        let limit = schur_warning_threshold(plan.pivots.len() + plan.kept.len());
        for p in &plan.pivots {
            let d = x[p.diagonal];
            if !d.is_finite() || d.abs() <= limit * scale[p.diagonal] {
                return Err(error("unresolved block Schur pivot"));
            }
            let mut t = p.targets;
            for &(_, l) in &plan.edges[p.lower.clone()] {
                if d.abs() < 0.1 * x[l].abs() {
                    return Err(error("block Schur requires pivoting"));
                }
                x[l] /= d;
                scale[l] /= d.abs();
                for &(_, u) in &plan.edges[p.upper.clone()] {
                    let s = plan.targets[t];
                    x[s] -= x[l] * x[u];
                    scale[s] += scale[l] * scale[u];
                    t += 1;
                }
            }
        }
        for (v, &s) in self.values.iter_mut().zip(&plan.sources) {
            if !x[s].is_finite()
                || !scale[s].is_finite()
                || (scale[s] > 0. && x[s].abs() <= limit * scale[s])
            {
                return Err(error("cancelled block Schur entry"));
            }
            *v = x[s];
        }
        Ok(())
    }

    pub(super) fn dimension(&self) -> usize {
        self.rhs.len()
    }

    pub(super) fn rank_warning(&mut self, plan: &Plan, full_dim: usize) -> bool {
        // Individually resolved entries can still form nearly dependent
        // columns. Carry the pre-cancellation row sums into the LU check.
        // The separator RHS is scratch once the solution has been expanded.
        let slots = plan.symbolic.slots().1;
        let limit = schur_warning_threshold(full_dim);
        let mut dominant = true;
        for (i, scale) in self.rhs.iter_mut().enumerate() {
            *scale = 0.;
            let (mut diagonal, mut off) = (0., 0.);
            for s in plan.matrix.row_slots(i) {
                let k = slots[s];
                *scale += self.scales[plan.sources[k]];
                if plan.matrix.column_at(s) == i {
                    diagonal = self.values[k].abs();
                } else {
                    off += self.values[k].abs();
                }
            }
            dominant &= diagonal > off + limit * *scale;
        }
        // Strict diagonal dominance surviving the uncertainty already
        // proves nonsingularity without any extra triangular solves.
        !dominant && self.lu.numeric().schur_rank_warning(&self.rhs, full_dim)
    }

    pub(super) fn solve(
        &mut self,
        first: &super::Plan,
        system: &System<'_>,
        cancelled: &[f64],
        y: &mut Vec<f64>,
        trial: &mut Trial<'_>,
    ) -> Result<Metrics> {
        let plan = first.second.as_ref().unwrap();
        let start = Instant::now();
        // A prior one-stage fallback has no reusable second-level factors.
        if trial.stamp.is_some() && (!trial.same_reduction || !self.active()) {
            if let Err(e) = self.factor(plan, system.values, cancelled) {
                trial.timing.condense_reduce_time += start.elapsed();
                return Err(e);
            }
        }
        system.rhs.clone_into(y);
        for p in &plan.pivots {
            for &(i, l) in &plan.edges[p.lower.clone()] {
                let term = self.factors[l] * y[p.row];
                // A missing or zero transfer cannot change a -0 RHS.
                if term != 0. {
                    y[i] -= term;
                }
            }
        }
        for (b, &i) in self.rhs.iter_mut().zip(&plan.kept) {
            *b = y[i];
        }
        trial.timing.condense_reduce_time += start.elapsed();
        let reduced = System {
            matrix: &plan.matrix,
            values: &self.values,
            rhs: &self.rhs,
            workers: system.workers,
        };
        let metrics = self.lu.solve(reduced, &mut self.solution, trial)?;
        let start = Instant::now();
        for (&i, &x) in plan.kept.iter().zip(&self.solution) {
            y[i] = x;
        }
        for p in plan.pivots.iter().rev() {
            let mut sum = 0.;
            for &(j, u) in &plan.edges[p.upper.clone()] {
                sum += self.factors[u] * y[j];
            }
            y[p.row] = (y[p.row] - sum) / self.factors[p.diagonal];
        }
        // Check both interiors and separators against the unmodified
        // first complement. The final LU only checked the separator system.
        let slots = first.symbolic.slots().1;
        let a = system.matrix;
        let ok = all_rows(
            a.dim(),
            phase_workers(a.dim(), PAR_MIN_ROWS, system.workers),
            |i| {
                let mut residual = system.rhs[i];
                let mut scale = residual.abs();
                for s in a.row_slots(i) {
                    let term = system.values[slots[s]] * y[a.column_at(s)];
                    residual -= term;
                    scale += term.abs();
                }
                y[i].is_finite() && scale.is_finite() && residual.abs() <= RESIDUAL_TAU * scale
            },
        )?;
        trial.timing.condense_expand_time += start.elapsed();
        if !ok {
            return Err(error("block Schur residual failed"));
        }
        Ok(metrics)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::SparseLuMode;

    fn bits(x: &[f64]) -> Vec<u64> {
        x.iter().map(|v| v.to_bits()).collect()
    }

    fn rc_mesh(rows: usize, cols: usize) -> Result<(Circuit, Vec<(Node, Node)>)> {
        let mut b = CircuitBuilder::new();
        // Even corners have three neighbors. Only the RC spurs disappear
        // in the first pass, leaving a four-neighbor grid for the second.
        let cells: Vec<_> = (0..rows * cols)
            .map(|_| (b.private_node(), b.private_node()))
            .collect();
        for (i, &(node, spur)) in cells.iter().enumerate() {
            b.resistor(node, spur, 1.);
            b.capacitor(spur, GROUND, 1.);
            if i % cols != 0 {
                b.resistor(node, cells[i - 1].0, 1.);
            }
            if i >= cols {
                b.resistor(node, cells[i - cols].0, 2.);
            }
        }
        // Enable direct Newton stamping without grounding the grid.
        let d = b.private_node();
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        Ok((b.build()?, cells))
    }

    #[test]
    fn singular_mesh_rejects_zero_rhs_and_invalidates_chord() -> Result<()> {
        let (c, _) = rc_mesh(23, 23)?;
        let run = |workers| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let x = c.initial();
            c.stage(1., &x, 1., &[], &Backend::Sparse)?;
            assert!(c.workspace.lock().unwrap().direct_factor_current(1.));

            // With the capacitors open every constant grid voltage solves
            // the homogeneous equations, even with zero Newton residual.
            let err = c.stage(2., &x, 0., &[], &Backend::Sparse).unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
            let mut w = c.workspace.lock().unwrap();
            let state = w.condense.as_ref().unwrap();
            assert!(state.rank_warning);
            assert!(!state.second.as_ref().unwrap().active());
            assert!(!w.direct_factor_current(1.));
            assert!(!w.direct_factor_current(0.));
            drop(w);

            c.stage(3., &x, 1., &[], &Backend::Sparse)?;
            let mut w = c.workspace.lock().unwrap();
            assert!(w.direct_factor_current(1.));
            let state = w.condense.as_ref().unwrap();
            assert!(state.second.as_ref().unwrap().active());
            Ok(err)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn near_singular_mesh_verifies_rank_on_full_stamp() -> Result<()> {
        let (c, cells) = rc_mesh(23, 23)?;
        // Each shunt is resolved, but the common mode is weak relative
        // to the grid conductances. All grid and spur voltages should be 1 V.
        let k = 2_f64.powi(-28);
        let mut history = c.initial();
        for &(_, spur) in &cells {
            history[spur.0] = k;
        }
        let run = |workers| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let (x, _) = c.stage(1., &c.initial(), k, &history, &Backend::Sparse)?;
            let w = c.workspace.lock().unwrap();
            let state = w.condense.as_ref().unwrap();
            assert!(state.rank_warning);
            assert!(w.timing.condense_fallbacks > 0);
            assert!(!state.second.as_ref().unwrap().active());
            assert!(!state.valid);
            for &(node, spur) in &cells {
                for i in [node.0, spur.0] {
                    assert!((x[i] - 1.).abs() < 1e-12, "row {i}: {}", x[i]);
                }
            }
            Ok(bits(&x))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn large_mesh_two_stage_solve_and_chord_are_bit_exact() -> Result<()> {
        // A narrow grid keeps the second pass profitable even after fill.
        // Both parallel gathers have a partial final chunk.
        const ROWS: usize = 513;
        const COLS: usize = 9;
        let (c, cells) = rc_mesh(ROWS, COLS)?;
        let mut history = c.initial();
        let mut expected = c.initial();
        // An affine voltage profile has zero net grid current except at
        // the perimeter. The spur history supplies its capacitor current.
        let edge = |i, n| match i {
            0 => -1.,
            _ if i == n - 1 => 1.,
            _ => 0.,
        };
        for (i, &(node, spur)) in cells.iter().enumerate() {
            let (row, col) = (i / COLS, i % COLS);
            let v = 1. + col as f64 / 8. + row as f64 / 512.;
            expected[node.0] = v;
            expected[spur.0] = v;
            history[spur.0] = v;
            history[node.0] = edge(col, COLS) / 8. + edge(row, ROWS) / 1024.;
        }
        let check = |solution: &[f64]| {
            assert_eq!(solution.len(), expected.len());
            for (i, (&v, &target)) in solution.iter().zip(&expected).enumerate() {
                assert!((v - target).abs() < 1e-12, "row {i}: {v} vs {target}");
            }
        };
        let run = |workers| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let (x, _) = c.stage(1., &c.initial(), 1., &history, &Backend::Sparse)?;
            check(&x);
            let mut w = c.workspace.lock().unwrap();
            let state = w.condense.as_ref().unwrap();
            let first = &state.plan.matrix;
            let second = state.plan.second.as_ref().unwrap();
            assert_eq!(state.plan.blocks.len(), cells.len());
            assert!(first.dim() > PAR_MIN_ROWS && first.nnz() > PAR_MIN_VALUES);
            assert!(second.slots > first.nnz());
            assert!(state.second.as_ref().unwrap().active());
            assert_eq!(w.timing.condensed_rows, cells.len() + second.pivots.len());
            let calls = w.lu_calls;
            let mut y = Vec::new();
            w.direct_csc = true;
            w.rhs.fill(-0.);
            w.direct_solve(1., &mut y, RankPolicy::Strict).unwrap()?;
            assert_eq!(y.len(), x.len());
            for (i, v) in y.iter().enumerate() {
                assert_eq!(v.to_bits(), (-0_f64).to_bits(), "row {i}");
            }
            w.rhs.copy_from_slice(&history);
            w.direct_solve(1., &mut y, RankPolicy::Strict).unwrap()?;
            assert_eq!(w.lu_calls, calls);
            assert_eq!(w.timing.condense_fallbacks, 0);
            check(&y);
            Ok((bits(&x), bits(&y)))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn rc_ring_reduces_twice_and_replays_chords() -> Result<()> {
        // Each private spur is a stage-one block. Its attachment has
        // degree three until that elimination reveals the ring.
        let mut b = CircuitBuilder::new();
        let ring: Vec<_> = (0..644).map(|_| b.private_node()).collect();
        for (i, &node) in ring.iter().enumerate() {
            let spur = b.private_node();
            b.resistor(node, spur, 1.);
            b.resistor(spur, GROUND, 2.);
            b.capacitor(spur, GROUND, 0.25);
            b.resistor(node, ring[(i + 1) % ring.len()], 4.);
        }
        b.diode(ring[0], GROUND, 1e-14, 0.026);
        b.current(GROUND, ring[1], Source::Dc(0.01));
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let (x, _) = c.stage(1., &c.initial(), 1., &[], &Backend::Sparse)?;
            let mut w = c.workspace.lock().unwrap();
            assert!(w.direct_factor_current(1.));
            assert!(!w.direct_factor_current(1_f64.next_up()));
            let state = w.condense.as_ref().unwrap();
            let plan = state.plan.second.as_ref().unwrap();
            assert_eq!(state.plan.matrix.dim(), ring.len());
            assert!(state.lu.is_none());
            assert!(state.second.as_ref().unwrap().active());
            assert!(plan.kept.len() < ring.len() / 4);
            assert!(plan.matrix.nnz() < state.plan.matrix.nnz() / 4);
            assert_eq!(w.timing.condensed_rows, x.len() - plan.kept.len());
            assert_eq!(w.timing.condense_fallbacks, 0);
            let calls = w.lu_calls;
            let mut y = Vec::new();
            // The final residual visit cleared the direct RHS flag.
            w.direct_csc = true;
            w.rhs.fill(-0.);
            w.direct_solve(1., &mut y, RankPolicy::Strict).unwrap()?;
            assert_eq!(bits(&y), bits(&vec![-0.; x.len()]));
            w.rhs[ring[2].0] = 0.125;
            w.direct_solve(1., &mut y, RankPolicy::Strict).unwrap()?;
            assert_eq!(w.lu_calls, calls);
            assert!(y[ring[2].0] > 0.);
            w.fused.as_mut().unwrap().values[0] += 1.;
            assert!(!w.direct_factor_current(1.));
            Ok((bits(&x), bits(&y)))
        };
        let serial = run(1)?;
        assert_eq!(serial, run(20)?);
        let reference = c.worker_clone()?;
        let (x, _) = reference.stage(1., &reference.initial(), 1., &[], &Backend::Sparse)?;
        for (v, &expected) in serial.0.into_iter().zip(&x) {
            assert!((f64::from_bits(v) - expected).abs() <= 1e-13);
        }
        Ok(())
    }

    #[test]
    fn cancelled_separator_cannot_supply_a_pivot() -> Result<()> {
        let mut a = Matrix::new(2);
        for i in 0..2 {
            for j in 0..2 {
                a.add(i, j, 1.);
            }
        }
        a.freeze();
        let full = NewtonPlan::analyze(&a)?;
        let plan = Plan::compile(&a, full.slots(), vec![true, false]).unwrap();
        let mut state = State::new(&plan, 1)?;
        let mut values = [1.; 4];
        values[3] = 1_f64.next_up();
        assert!(state.factor(&plan, &values, &[0.; 4]).is_err());
        values[3] = 2.;
        state.factor(&plan, &values, &[0.; 4])?;
        assert_eq!(state.values, [1.]);
        Ok(())
    }

    #[test]
    fn rounded_separator_cannot_restore_an_exact_column_dependency() -> Result<()> {
        // Column 2 is exactly column 0 + column 1. Eliminating row 0
        // rounds the two identical separator columns differently.
        let rows = [
            [12582912., 4194304., 16777216.],
            [4194304., 1398102., 5592406.],
            [4194304., 1398101., 5592405.],
        ];
        let mut a = Matrix::new(3);
        for (i, row) in rows.iter().enumerate() {
            assert_eq!(row[0] + row[1], row[2]);
            for (j, &v) in row.iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a.freeze();
        let full = NewtonPlan::analyze(&a)?;
        let mut plan = super::super::Plan::from_blocks(&a, &full, vec![], 0).unwrap();
        let second = Plan::compile(&a, full.slots(), vec![true, false, false]).unwrap();
        assert_eq!(second.kept, [1, 2]);
        plan.second = Some(second);
        let plan = Arc::new(plan);
        let slots = full.slots().1;
        let mut values = vec![0.; a.nnz()];
        for (&s, &v) in slots.iter().zip(rows.iter().flatten()) {
            values[s] = v;
        }
        assert!(crate::linear::verify_csc_rank(&a, slots, &values).is_err());
        for workers in [1, 20] {
            let mut state = super::super::State::new(plan.clone(), workers)?;
            let result = state.try_iteration(
                System {
                    matrix: &a,
                    values: &values,
                    rhs: &[-0.; 3],
                    workers,
                },
                Stamp {
                    k: 1.,
                    iter: 0,
                    mode: SparseLuMode::CrossStageRefactor,
                    limited: false,
                    calls: &mut (0, 0),
                },
                &mut Vec::new(),
                RankPolicy::Strict,
                &mut NewtonTiming::default(),
            );
            assert!(matches!(result, Iteration::VerifyRank));
            assert!(!state.second.as_ref().unwrap().active());
        }
        Ok(())
    }

    #[test]
    fn singular_and_ill_conditioned_separators_invalidate_chords() -> Result<()> {
        // Eliminating row 0 leaves [[1, 1], [1, 1 + gap]]. Each entry
        // is resolved, but the row scales before cancellation are >= 66.
        let rows = [[1., 4., 4.], [4., 17., 17.], [4., 17., 17.]];
        let mut a = Matrix::new(3);
        for (i, row) in rows.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a.freeze();
        let full = NewtonPlan::analyze(&a)?;
        let slots = full.slots().1;
        let mut plan = super::super::Plan::from_blocks(&a, &full, vec![], 0).unwrap();
        plan.second = Some(Plan::compile(&a, full.slots(), vec![true, false, false]).unwrap());
        let plan = Arc::new(plan);
        let run = |workers| -> Result<_> {
            let mut state = super::super::State::new(plan.clone(), workers)?;
            let mut values = vec![0.; a.nnz()];
            for (&s, &v) in slots.iter().zip(rows.iter().flatten()) {
                values[s] = v;
            }
            let mut y = Vec::new();
            let mut timing = NewtonTiming::default();
            let mut calls = (0, 0);
            let resolved = 2_f64.powi(-16);
            let weak = 2_f64.powi(-20);
            for (iter, gap) in [resolved, 0., resolved, weak, resolved]
                .into_iter()
                .enumerate()
            {
                values[slots[a.slot(2, 2)]] = 17. + gap;
                let system = |rhs| System {
                    matrix: &a,
                    values: &values,
                    rhs,
                    workers,
                };
                let result = state.try_iteration(
                    system(&[-0.; 3]),
                    Stamp {
                        k: 1.,
                        iter,
                        mode: SparseLuMode::CrossStageRefactor,
                        limited: false,
                        calls: &mut calls,
                    },
                    &mut y,
                    RankPolicy::Strict,
                    &mut timing,
                );
                let second = state.second.as_ref().unwrap();
                assert_eq!(second.values, [1., 1., 1., 1. + gap]);
                assert_eq!(second.active(), gap == resolved);
                assert_eq!(state.matches_chord(1.), gap == resolved);
                if gap == 0. {
                    assert!(matches!(result, Iteration::Fallback));
                    assert!(crate::linear::verify_csc_rank(&a, slots, &values).is_err());
                } else if gap == weak {
                    // A zero residual cannot certify uniqueness. The full
                    // matrix still passes the independent rank check.
                    assert!(matches!(result, Iteration::VerifyRank));
                    crate::linear::verify_csc_rank(&a, slots, &values)?;
                } else {
                    assert!(matches!(result, Iteration::Solved(m) if !m.reused_factor));
                    assert_eq!(bits(&y), bits(&[-0.; 3]));
                    let rhs = [1., 4., 4. + gap];
                    state.solve(system(&rhs), &mut y, RankPolicy::Strict, &mut timing, None)?;
                    assert_eq!(bits(&y), bits(&[1., -1., 1.]));
                }
            }
            Ok((calls, bits(&y)))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn asymmetric_fill_zero_pivot_fallback_and_recovery() -> Result<()> {
        // Only the first two rows can be eliminated. A one-way edge
        // creates (2,3) through both pivots. The reverse edge already exists.
        let mut a = Matrix::new(4);
        for (i, j, v) in [
            (0, 0, 2.),
            (0, 1, 1.),
            (1, 1, 4.),
            (1, 3, -1.),
            (2, 0, 1.),
            (2, 2, 3.),
            (3, 3, 2.),
            (3, 2, 1.),
        ] {
            a.add(i, j, v);
        }
        a.freeze();
        let full = NewtonPlan::analyze(&a)?;
        let mut plan = super::super::Plan::from_blocks(&a, &full, vec![], 0).unwrap();
        let second = Plan::compile(&a, full.slots(), vec![true, true, false, false]).unwrap();
        assert_eq!(second.pivots.len(), 2);
        assert_eq!(second.kept, [2, 3]);
        plan.second = Some(second);
        let plan = Arc::new(plan);
        let slots = full.slots().1;
        let mut values = vec![0.; a.nnz()];
        for i in 0..a.dim() {
            for &(j, v) in a.row(i) {
                values[slots[a.slot(i, j)]] = v;
            }
        }
        for mode in [
            SparseLuMode::CrossStageRefactor,
            SparseLuMode::FullFactorPerStage,
        ] {
            let mut state = super::super::State::new(plan.clone(), 1)?;
            let mut timing = NewtonTiming::default();
            let mut calls = (0, 0);
            let mut y = Vec::new();
            for (iter, d) in [2., 2., 0., 3., 3.].into_iter().enumerate() {
                values[slots[a.slot(0, 0)]] = d;
                let system = System {
                    matrix: &a,
                    values: &values,
                    rhs: &[d + 2., 4., 10., 11.],
                    workers: 1,
                };
                let stamp = Stamp {
                    k: 1.,
                    iter,
                    mode,
                    limited: false,
                    calls: &mut calls,
                };
                let m =
                    state.solve(system, &mut y, RankPolicy::Strict, &mut timing, Some(stamp))?;
                assert_eq!(
                    m.reused_factor,
                    iter == 1 && mode == SparseLuMode::CrossStageRefactor
                );
                assert_eq!(state.second.as_ref().unwrap().active(), d != 0.);
                assert_eq!(state.lu.is_some(), iter >= 2);
                assert_eq!(state.lu.as_ref().is_some_and(|lu| lu.valid), d == 0.);
                assert!(state.matches_chord(1.));
                assert_eq!(timing.condensed_rows, if d == 0. { 0 } else { 2 });
                for (v, expected) in y.iter().zip([1., 2., 3., 4.]) {
                    assert!((v - expected).abs() < 1e-12);
                }
            }
            assert_eq!(timing.condense_fallbacks, 1);
            state.reset();
            assert!(!state.matches_chord(1.));
        }
        Ok(())
    }
}
