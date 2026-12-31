use super::super::{CscPattern, HelixLu};
use super::{NdEliminationSummary, OrderingPolicy, OrderingSelection};
use zams_lin::sparse_lu::ordering::nested_dissection::{with_ordering, Request};

impl HelixLu {
    /// Select on the actual matched structure and use the winning permutation
    /// directly. The ordinary HELIX plan cache remains private to default AMD.
    /// AutoPex requires over 10% less fill and strictly fewer refactor flops
    /// both locally and across all blocks. Both orders retain BTF boundaries
    /// and count each off-block slot once, with no refactor work.
    /// Forced ND applies to any single block, but only to AutoPex-eligible
    /// blocks in a BTF decomposition so small or sparse islands retain AMD.
    pub fn analyze_with_ordering(
        a: &CscPattern,
        values: &[f64],
        workers: usize,
        policy: OrderingPolicy,
    ) -> crate::Result<(Self, OrderingSelection)> {
        if policy.bypass(a) {
            let lu = Self::analyze(a, values, workers)?;
            return Ok((lu, OrderingSelection::default()));
        }
        let (lu, request) = Self::analyze_requested(a, values, workers, Some(policy))?;
        let report = request
            .selection
            .into_inner()
            .ok_or_else(|| crate::error("missing HELIX ordering selection"))?;
        Ok((lu, report))
    }

    /// Analyze one matched block with nested dissection. The returned tree is
    /// in column coordinates after row matching. Use original CSC slots for
    /// factorization and original coordinates for solves, as with `analyze`.
    pub fn analyze_nested_dissection(
        a: &CscPattern,
        values: &[f64],
        workers: usize,
    ) -> crate::Result<(Self, NdEliminationSummary)> {
        let (lu, request) = Self::analyze_requested(a, values, workers, None)?;
        let summary = request
            .summary
            .into_inner()
            .filter(|s| s.perm == lu.symbolic.perm)
            .ok_or_else(|| crate::error("missing HELIX nested dissection order"))?;
        Ok((lu, summary))
    }

    fn analyze_requested(
        a: &CscPattern,
        values: &[f64],
        workers: usize,
        policy: Option<OrderingPolicy>,
    ) -> crate::Result<(Self, Request)> {
        with_ordering(a, policy, |pattern| {
            Self::analyze_with(pattern, Some(values), workers, Some(&mut None))
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::{Csc, Matrix};
    use zams_lin::sparse_lu::ordering::nested_dissection::{select_matched, symbolic_cost};
    use OrderingPolicy::*;

    fn stamp(m: &Matrix) -> (CscPattern, Vec<f64>) {
        let a = CscPattern::from_matrix(m).unwrap().pattern;
        (a, Csc::from(m).values)
    }

    fn fill(lu: &HelixLu) -> Option<usize> {
        let s = lu.stats();
        Some(s.nnz_l + s.nnz_u + s.nnz_off_block - lu.symbolic.perm.len())
    }

    fn solve_bits(lu: &HelixLu, a: &CscPattern, values: &[f64], exact: &[f64]) -> Vec<u64> {
        let mut rhs = vec![0.; a.n];
        for (j, &x) in exact.iter().enumerate() {
            for s in a.column(j) {
                rhs[a.row_idx[s]] += values[s] * x;
            }
        }
        // The packed serial solve also honors segmented BTF coupling sums.
        let mut data = Vec::new();
        let mut work = vec![0.; a.n];
        let mut serial = vec![0.; a.n];
        lu.pack(&mut data)
            .solve(&data, &rhs, &mut serial, &mut work);
        lu.solve(&mut rhs, &mut work);
        for (i, &x) in rhs.iter().enumerate() {
            assert_eq!(x.to_bits(), serial[i].to_bits(), "row {i}");
            assert!((x - exact[i]).abs() < 1e-13, "row {i}");
        }
        rhs.into_iter().map(f64::to_bits).collect()
    }

    // Grounded traces with lateral, fringe and interlayer coupling.
    fn mesh(w: usize, layers: usize, coupled: bool) -> Matrix {
        let plane = w * w;
        let mut m = Matrix::new(plane * layers);
        for j in 0..m.dim() {
            let (x, y) = (j % w, j / w % w);
            m.add(j, j, 0.5);
            let below = j >= plane;
            for (present, stride, g) in [
                (x > 0, 1, 1.),
                (y > 0, w, 0.25),
                (coupled && y > 0 && x > 0, w + 1, 0.0625),
                (coupled && y > 0 && x + 1 < w, w - 1, 0.0625),
                (coupled && layers == 1 && y > 1, 2 * w, 0.03125),
                (below, plane, 0.25),
                (below && x > 0, plane + 1, 0.0625),
                (below && x + 1 < w, plane - 1, 0.0625),
                (below && y > 0, plane + w, 0.0625),
                (below && y + 1 < w, plane - w, 0.0625),
            ] {
                if present {
                    let i = j - stride;
                    m.add(j, j, g);
                    m.add(i, i, g);
                    m.add(i, j, -g);
                    m.add(j, i, -g);
                }
            }
        }
        m
    }

    #[test]
    fn interleaved_meshes_ignore_external_edges_in_both_local_orders() {
        let (grid, grid_values) = stamp(&mesh(64, 1, true));
        let identity: Vec<_> = (0..grid.n).collect();
        let (single, order) = select_matched(&grid, &identity, AutoPex);
        assert_eq!(single.chosen, NestedDissection);
        let mut pair = CscPattern {
            n: 2 * grid.n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        // Even and odd columns are separate meshes. Swap matched rows
        // and couple every odd column to the matched row of column zero.
        let matched: Vec<_> = (0..pair.n).map(|j| j ^ 1).collect();
        let mut values = Vec::new();
        for j in 0..pair.n {
            pair.row_idx.extend(
                grid.column(j / 2)
                    .map(|s| matched[2 * grid.row_idx[s] + j % 2]),
            );
            values.extend_from_slice(&grid_values[grid.column(j / 2)]);
            if j % 2 == 1 {
                pair.row_idx.push(matched[0]);
                values.push(-0.0625);
            }
            pair.col_ptr.push(pair.row_idx.len());
        }
        let factor =
            |policy, workers| HelixLu::factor_with_policy(&pair, &values, workers, policy).unwrap();
        let amd = factor(AmdDefault, 1);
        assert_eq!(amd.stats().nnz_off_block, grid.n);
        assert_eq!(fill(&amd), single.amd_nnz.map(|n| 2 * n + grid.n));
        let nd = factor(NestedDissection, 1);
        let report = nd.ordering_selection();
        assert_eq!(report.chosen, NestedDissection);
        assert_eq!(report.amd_nnz, fill(&amd));
        assert_eq!(report.nd_nnz, fill(&nd));
        assert_eq!(nd.stats().nnz_off_block, grid.n);
        assert_eq!(report.nd_nnz, single.nd_nnz.map(|n| 2 * n + grid.n));
        assert!(report.fill_reduction > 0.1);
        let (order, ends) = order.unwrap();
        assert_eq!(ends, [grid.n]);
        let cost = symbolic_cost(&grid, &identity, &order, true);
        let flops = |lu: &HelixLu| u128::from(lu.symbolic_cost_model().refactor_flops);
        assert_eq!(flops(&nd), 2 * cost.flops);
        assert!(flops(&nd) < flops(&amd));
        eprintln!(
            "coupled meshes {report:?}, flops {} -> {}",
            flops(&amd),
            flops(&nd)
        );
        for side in 0..2 {
            for (k, &j) in order.iter().enumerate() {
                assert_eq!(nd.symbolic.perm[side * grid.n + k], 2 * j + side);
            }
        }

        let exact: Vec<_> = (0..pair.n).map(|i| (i % 37) as f64 / 32. - 0.5).collect();
        let expected = solve_bits(&nd, &pair, &values, &exact);
        for workers in [1, 4, 8] {
            let auto = factor(AutoPex, workers);
            assert_eq!(auto.ordering_selection(), report);
            assert_eq!(auto.symbolic.perm, nd.symbolic.perm);
            assert_eq!(auto.stats().nnz_off_block, grid.n);
            assert_eq!(fill(&auto), report.nd_nnz);
            assert_eq!(flops(&auto), flops(&nd));
            assert_eq!(solve_bits(&auto, &pair, &values, &exact), expected);
        }
    }

    #[test]
    fn dense_couplings_veto_nd_on_global_flops_alone() {
        let (mut a, mut values) = stamp(&mesh(64, 1, true));
        let n = a.n;
        // Each added column already touches every mesh row. A single
        // range adds no coupling slots, but updates every L column again.
        for _ in 0..100 {
            a.row_idx.extend(0..n);
            values.extend(std::iter::repeat_n(-0.0625, n));
            a.row_idx.push(a.n);
            values.push(1.);
            a.n += 1;
            a.col_ptr.push(a.row_idx.len());
        }
        let amd = HelixLu::analyze(&a, &values, 1).unwrap();
        let (nd, forced) =
            HelixLu::analyze_with_ordering(&a, &values, 1, NestedDissection).unwrap();
        assert!(forced.fill_reduction > 0.1);
        let identity: Vec<_> = (0..a.n).collect();
        let single = symbolic_cost(&a, &identity, &nd.symbolic.perm, false);
        assert_eq!(Some(single.nnz), forced.nd_nnz);
        assert!(single.flops > u128::from(amd.symbolic_cost_model().refactor_flops));
        // With the BTF ranges intact these couplings cost no refactor work.
        assert_eq!(nd.plan_metadata().off_block_nnz, 100 * n);
        assert!(nd.symbolic_cost_model().refactor_flops < amd.symbolic_cost_model().refactor_flops);
        let (choice, order) = select_matched(&a, &identity, AutoPex);
        assert_eq!(choice, forced);
        let (perm, ends) = order.unwrap();
        assert_eq!(perm, nd.symbolic.perm);
        assert!(ends.into_iter().eq(n..=a.n));
    }

    #[test]
    fn off_block_slots_do_not_qualify_a_sparse_ring() {
        let mut m = Matrix::new(257);
        m.add(0, 0, 1.);
        for i in 1..=256 {
            let j = 1 + i % 256;
            m.add(i, i, 4.);
            m.add(i, j, -1.);
            m.add(j, i, -1.);
            m.add(0, i, -0.125);
        }
        let (a, _) = stamp(&m);
        assert!(!AutoPex.bypass(&a));
        assert_eq!(a.select_ordering_for_pattern(AutoPex), Default::default());
        assert_eq!(
            a.select_ordering_for_pattern(NestedDissection),
            Default::default()
        );
    }

    #[test]
    fn auto_pex_orders_matched_blocks_independently_and_preserves_solve_bits() {
        let grid = mesh(64, 1, true);
        let mut control = mesh(16, 1, false);
        control.add(0, 2, 0.125);
        let small = mesh(15, 1, true);
        let branch = 1 + grid.dim();
        let mid = branch + 1;
        let tail = mid + control.dim();
        let mut m = Matrix::new(tail + small.dim() + 2);
        for (start, block) in [(1, &grid), (mid, &control), (tail, &small)] {
            for i in 0..block.dim() {
                for &(j, v) in block.row(i) {
                    m.add(start + i, start + j, v);
                }
            }
        }
        // Grounded voltage source, currents controlled by mesh voltages,
        // and two isolated nodes. Matching swaps the source and its branch.
        m.add(0, 0, 0.25);
        m.add(0, branch, 1.);
        m.add(branch, 0, 1.);
        for j in (1..branch).step_by(16) {
            m.add(0, j, -0.0625);
        }
        for j in m.dim() - 2..m.dim() {
            m.add(j, j, 1.);
        }
        let (a, v) = stamp(&m);
        let mut matched: Vec<_> = (0..a.n).collect();
        matched.swap(0, branch);
        let (amd, ends) = super::super::btf_amd(&a, &matched);
        assert_eq!(ends, [1, 2, mid, tail, a.n - 2, a.n - 1, a.n]);
        let (choice, auto) = select_matched(&a, &matched, AutoPex);
        let (auto, auto_ends) = auto.unwrap();
        let (forced, forced_ends) = select_matched(&a, &matched, NestedDissection).1.unwrap();
        assert_eq!(auto_ends, ends);
        assert_eq!(forced_ends, ends);
        assert_eq!(choice.chosen, NestedDissection);
        assert_eq!(a.select_ordering_for_pattern(AutoPex), choice);
        assert_eq!(&auto[..2], &amd[..2]);
        assert_eq!(&auto[mid..], &amd[mid..]);
        assert_eq!(&forced[..mid], &auto[..mid]);
        assert_ne!(&forced[mid..tail], &amd[mid..tail]);
        assert_eq!(&forced[tail..], &amd[tail..]);
        let (isolated, _) = stamp(&grid);
        let identity: Vec<_> = (0..grid.dim()).collect();
        let (mesh_order, _) = select_matched(&isolated, &identity, AutoPex).1.unwrap();
        assert!(auto[2..mid]
            .iter()
            .copied()
            .eq(mesh_order.iter().map(|j| j + 1)));
        let amd_order: Vec<_> = amd[2..mid].iter().map(|j| j - 1).collect();
        let old = symbolic_cost(&isolated, &identity, &amd_order, true);
        let new = symbolic_cost(&isolated, &identity, &mesh_order, true);
        assert!(new.beats(old));

        let mut baseline = HelixLu::analyze(&a, &v, 1).unwrap();
        baseline.factor(&v).unwrap();
        assert_eq!(choice.amd_nnz, fill(&baseline));
        let flops = |lu: &HelixLu| lu.symbolic_cost_model().refactor_flops as u128;
        let exact: Vec<_> = (0..a.n).map(|i| (i % 37) as f64 / 32. - 0.5).collect();
        let solve = |workers| {
            let (mut lu, report) =
                HelixLu::analyze_with_ordering(&a, &v, workers, AutoPex).unwrap();
            assert_eq!(report, choice);
            assert_eq!(lu.symbolic.perm, auto);
            lu.factor(&v).unwrap();
            assert_eq!(lu.stats().repivots, 0);
            assert_eq!(report.nd_nnz, fill(&lu));
            assert_eq!(flops(&baseline) - flops(&lu), old.flops - new.flops);
            assert_eq!(lu.stats().nnz_off_block, baseline.stats().nnz_off_block);
            solve_bits(&lu, &a, &v, &exact)
        };
        let serial = solve(1);
        assert_eq!(serial, solve(4));
        assert_eq!(serial, solve(8));
    }

    #[test]
    fn asymmetric_nd_solves_match_through_pivot_fallback_and_recovery() {
        use crate::sparse_lu::RefactorStatus::Repivoted;

        let mut grid = mesh(16, 1, false);
        grid.add(0, 2, 0.125);
        for coupled in [false, true] {
            let (mut a, mut v) = stamp(&grid);
            if coupled {
                // A dense pair drives the mesh through one off-block slot.
                let n = a.n;
                a.row_idx.extend([0, n, n + 1, n, n + 1]);
                a.col_ptr.extend([v.len() + 3, v.len() + 5]);
                v.extend([-0.125, 4., 1., 1., 4.]);
                a.n += 2;
            }
            let exact: Vec<_> = (0..a.n).map(|i| (i % 37) as f64 / 32. - 0.5).collect();
            let rejected = a.select_ordering_for_pattern(AutoPex);
            assert_eq!(rejected.chosen, AmdDefault);
            let run = |workers| {
                let mut lu =
                    HelixLu::factor_with_policy(&a, &v, workers, NestedDissection).unwrap();
                let report = lu.ordering_selection();
                assert_eq!(report.chosen, NestedDissection);
                assert_eq!(report.nd_nnz, rejected.nd_nnz);
                assert_eq!(report.nd_nnz, fill(&lu));
                assert_eq!(lu.stats().nnz_off_block, usize::from(coupled));
                let initial = solve_bits(&lu, &a, &v, &exact);
                let pivot = a
                    .column(lu.symbolic.perm[0])
                    .find(|&s| a.row_idx[s] == lu.symbolic.row_perm[0])
                    .unwrap();
                let mut changed = v.clone();
                changed[pivot] = 0.;
                assert_eq!(lu.refactor(&changed).unwrap(), Repivoted);
                let pivoted = solve_bits(&lu, &a, &changed, &exact);
                // Keep the pivoted order latched until the next full factor.
                changed[pivot] = -0.25;
                assert_eq!(lu.refactor(&changed).unwrap(), Repivoted);
                assert_eq!(lu.stats().repivots, 1);
                let latched = solve_bits(&lu, &a, &changed, &exact);
                lu.factor(&v).unwrap();
                assert_eq!(fill(&lu), report.nd_nnz);
                assert_eq!(solve_bits(&lu, &a, &v, &exact), initial);
                (initial, pivoted, latched)
            };
            let one = run(1);
            assert_eq!(one, run(4));
            assert_eq!(one, run(8));
        }
    }

    #[test]
    fn explicit_nd_preserves_original_mesh_fill() {
        for (w, layers, nnz) in [(64, 1, 320_368), (14, 14, 563_380)] {
            let (a, v) = stamp(&mesh(w, layers, true));
            let (mut lu, schedule) = HelixLu::analyze_nested_dissection(&a, &v, 1).unwrap();
            assert_eq!(schedule, a.nested_dissection().unwrap());
            lu.factor(&v).unwrap();
            assert_eq!(fill(&lu), Some(nnz));
        }
    }

    #[test]
    fn auto_pex_counts_match_helix_and_solves_match_across_workers() {
        for (w, layers, gain) in [(64, 1, 0.20), (14, 14, 0.40)] {
            let m = mesh(w, layers, true);
            let (a, v) = stamp(&m);
            let report = a.select_ordering_for_pattern(AutoPex);
            eprintln!("{w}x{w}x{layers} {report:?}");
            assert_eq!(report.chosen, NestedDissection);
            assert!(report.fill_reduction >= gain, "{report:?}");
            let mut amd = HelixLu::analyze(&a, &v, 1).unwrap();
            amd.factor(&v).unwrap();
            assert_eq!(report.amd_nnz, fill(&amd));
            let exact: Vec<_> = (0..a.n)
                .map(|i| (i * 37 % 4093) as f64 / 2048. - 1.)
                .collect();
            let solve = |workers| {
                let (mut lu, choice) =
                    HelixLu::analyze_with_ordering(&a, &v, workers, AutoPex).unwrap();
                assert_eq!(choice, report);
                lu.factor(&v).unwrap();
                assert_eq!(lu.stats().repivots, 0);
                assert_eq!(choice.nd_nnz, fill(&lu));
                (
                    lu.symbolic.perm.clone(),
                    choice.fill_reduction.to_bits(),
                    solve_bits(&lu, &a, &v, &exact),
                )
            };
            let serial = solve(1);
            assert_eq!(serial, solve(4));
            assert_eq!(serial, solve(8));
        }
    }

    #[test]
    fn auto_pex_rejects_marginal_gain_and_skips_small_trees_and_islands() {
        let mut grid = mesh(16, 1, false);
        grid.add(0, 2, 0.125); // one asymmetric control stamp
        let (a, v) = stamp(&grid);
        let choice = a.select_ordering_for_pattern(AutoPex);
        assert_eq!(choice.chosen, AmdDefault);
        assert!(choice.fill_reduction > 0. && choice.fill_reduction < 0.1);
        let (mut nd, forced) = HelixLu::analyze_with_ordering(&a, &v, 1, NestedDissection).unwrap();
        nd.factor(&v).unwrap();
        assert_eq!(forced.chosen, NestedDissection);
        assert_eq!(choice.nd_nnz, fill(&nd));
        let mut tree = Matrix::new(2049);
        for i in 1..tree.dim() {
            tree.add(i, i / 2, -1.);
            tree.add(i / 2, i, -1.);
        }
        let mut islands = Matrix::new(512);
        for j in 0..512 {
            for k in 0..4 {
                islands.add(j, j / 4 * 4 + k, 1.);
            }
        }
        let small = mesh(15, 1, true);
        let empty = Matrix::new(0);
        for mut m in [empty, Matrix::new(1), small, grid, tree, islands] {
            for j in 0..m.dim() {
                m.add(j, j, 5.);
            }
            let (a, v) = stamp(&m);
            let auto = a.select_ordering_for_pattern(AutoPex);
            assert_eq!(auto.chosen, AmdDefault);
            assert_eq!(auto.nd_nnz.is_some(), a.n == 256);
            let (lu, report) = HelixLu::analyze_with_ordering(&a, &v, 1, AutoPex).unwrap();
            let mut amd = HelixLu::analyze(&a, &v, 1).unwrap();
            assert_eq!(report, auto);
            assert_eq!(lu.symbolic.perm, amd.symbolic.perm);
            if auto.amd_nnz.is_some() {
                amd.factor(&v).unwrap();
                assert_eq!(auto.amd_nnz, fill(&amd));
            }
        }
    }

    #[test]
    fn empty_or_malformed_csc_fails_closed() {
        for n in [0, 1, 512] {
            let (a, _) = stamp(&Matrix::new(n));
            assert_eq!(a.select_ordering_for_pattern(AutoPex), Default::default());
        }
        let (mut a, _) = stamp(&mesh(16, 1, true));
        a.row_idx[0] = a.n;
        assert_eq!(a.select_ordering_for_pattern(AutoPex).chosen, AmdDefault);
        a.col_ptr.pop();
        assert_eq!(a.select_ordering_for_pattern(AutoPex).chosen, AmdDefault);
    }
}
