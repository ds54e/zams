//! Two extracted power meshes with a pair of CMOS stages per cell.
use super::{CscPattern, HelixLu, RefactorStatus, Result, PLANS, WIDTH};
use crate::linear::{Factorization, Matrix, BACKWARD_LIMIT, RELATIVE_LIMIT};
use std::time::{Duration, Instant};

fn resistor(a: &mut Matrix, i: usize, j: usize, g: f64) {
    a.add(i, i, g);
    a.add(j, j, g);
    a.add(i, j, -g);
    a.add(j, i, -g);
}

fn grid(side: usize, bias: f64) -> Matrix {
    let (w, h) = (5 * side, 4 * side);
    let mesh = w * h;
    let rails = 2 * mesh;
    let signals = rails + 2;
    let internal = signals + 2 * side * side;
    let mut a = Matrix::new(internal + 8 * side * side);
    for rail in 0..2 {
        a.add(rails + rail, rails + rail, 10.);
        for y in 0..h {
            for x in 0..w {
                let i = rail * mesh + y * w + x;
                if x + 1 < w {
                    resistor(&mut a, i, i + 1, 0.8);
                }
                // Stagger vertical links between full-height straps.
                if y + 1 < h && (x.is_multiple_of(5) || (x + y).is_multiple_of(2)) {
                    resistor(&mut a, i, i + w, 0.5);
                }
                if x == 0 || x + 1 == w {
                    resistor(&mut a, i, rails + rail, 1.);
                }
            }
        }
    }
    for cell in 0..side * side {
        let tap = (4 * (cell / side) + 1) * w + 5 * (cell % side) + 1;
        for t in 0..4 {
            let device = 4 * cell + t;
            let rail = t % 2;
            let d = signals + 2 * cell + t / 2;
            let g = if d == signals { internal - 1 } else { d - 1 };
            let s = rail * mesh + tap + t / 2 + rail * w;
            let b = rails + rail;
            let di = internal + 2 * device;
            let si = di + 1;
            // D, G, S, B and two internal nodes behind access resistors.
            resistor(&mut a, d, di, 0.04);
            resistor(&mut a, s, si, 0.06);
            resistor(&mut a, b, di, 1e-7);
            resistor(&mut a, g, si, 1e-9);
            resistor(&mut a, di, si, 0.001 * bias);
            let gm = bias * (1. + (device % 7) as f64 / 10.) * 0.0004;
            for (j, v) in [(g, gm), (b, 0.1 * gm), (si, -1.1 * gm)] {
                a.add(di, j, v);
                a.add(si, j, -v);
            }
        }
    }
    a.freeze();
    a
}

fn exercise(side: usize, budgets: &[usize], repeats: usize, max_fill: f64) -> Result<()> {
    let a = grid(side, 1.);
    let changed = grid(side, 1.125);
    let n = a.dim();
    let rhs: Vec<_> = (0..n).map(|i| (i % 37) as f64 * 1e-5 - 1.8e-4).collect();
    // Alternate two Newton biases so a repeated refactor cannot be an
    // identity update. Keep packing and error checks outside the timers.
    let mut reference = [None, None];
    for &workers in budgets {
        PLANS.with_borrow_mut(Vec::clear);
        let start = Instant::now();
        let mut f = Factorization::symbolic_sparse(&a, workers, &Default::default())?;
        let symbolic = start.elapsed();
        let lu = f.sparse_numeric().unwrap();
        let mut work = vec![0.; n];
        let mut x = rhs.clone();
        let mut refactor = Duration::ZERO;
        let mut solve = Duration::ZERO;
        let mut eta = 0_f64;
        let mut relative = 0_f64;
        let start = Instant::now();
        lu.factor(&a)?;
        let factor = start.elapsed();
        for step in 0..=repeats {
            let matrix = if step.is_multiple_of(2) { &a } else { &changed };
            if step > 0 {
                let start = Instant::now();
                let status = lu.refactor(matrix)?;
                refactor += start.elapsed();
                assert_eq!(status, RefactorStatus::Reused);
            }
            x.copy_from_slice(&rhs);
            let start = Instant::now();
            lu.solve(&mut x, &mut work);
            solve += start.elapsed();
            let (e, r) = matrix.ldl_residual(&x, &rhs, 1);
            assert!(e <= BACKWARD_LIMIT && r <= RELATIVE_LIMIT, "{e:e} {r:e}");
            eta = eta.max(e);
            relative = relative.max(r);
            let mut values = Vec::new();
            lu.pack(&mut values);
            values.extend_from_slice(&x);
            let bits: Vec<_> = values.into_iter().map(f64::to_bits).collect();
            let expected = reference[step % 2].get_or_insert_with(|| bits.clone());
            assert!(bits == *expected, "{workers}T step {step}");
        }
        let stats = lu.stats();
        assert_eq!(stats.factor_calls, 1);
        assert_eq!(stats.refactor_calls, repeats as u64);
        assert_eq!(stats.refactor_partial, repeats as u64);
        let nnz = stats.nnz_l + stats.nnz_u;
        let fill = nnz as f64 / a.nnz() as f64;
        eprintln!(
            "{workers}T n={n} nnz(A)={} nnz(L+U)={nnz} fill={fill:.3} \
             symbolic_sparse={symbolic:?} factor={factor:?} refactor={:?} solve={:?} \
             eta={eta:e} relative={relative:e} updated={} shape={:?}",
            a.nnz(),
            refactor / repeats as u32,
            solve / (repeats + 1) as u32,
            stats.updated_columns / repeats as u64,
            lu.shape().unwrap(),
        );
        assert!(fill < max_fill, "fill={fill}");
    }
    Ok(())
}

#[test]
fn pex_grid_refactor_and_solve_bits() -> Result<()> {
    exercise(10, &[1, 4, 8], 1, 9.)
}

#[test]
fn pex_pruned_reach_and_uncached_scatter_match_full_scans() -> Result<()> {
    let a = grid(10, 1.);
    let map = CscPattern::from_matrix(&a)?;
    let plan = HelixLu::newton_plan(&map.pattern)?;
    let mut lu = HelixLu::from_newton_plan(plan.clone(), 1);
    let mut values = vec![0.; a.nnz()];
    for (bits, slot) in a.value_bits().zip(map.csr_to_csc) {
        values[slot] = f64::from_bits(bits);
    }
    lu.factor(&values)?;
    assert_eq!(lu.scatter.slots.len(), a.dim());
    let mut seen = vec![usize::MAX; a.dim()];
    for (k, &(level, p)) in plan.position.iter().enumerate() {
        let c = lu.column(k);
        for &row in c.rows {
            seen[row] = k;
        }
        // Even on asymmetric stamps the full, unpruned L patterns of
        // all predecessors must be subsets of this column.
        for (j, _) in c.upper() {
            assert!(lu.column(j).lower().all(|(row, _)| seen[row] == k));
        }
        // Replay in pivot order with the original gap searches.
        let expected = c.values.to_vec();
        let (prev, cur) = lu.levels.split_at_mut(level);
        let panel = &mut cur[0][p / WIDTH];
        panel.numeric::<false>(p % WIDTH, prev, &plan.position, &lu.input, true, None);
        assert!(crate::sparse_lu::same_stamp(
            &expected,
            panel.column(p % WIDTH).values
        ));
    }
    Ok(())
}

#[test]
#[ignore = "release timing of a 31,252-row power-grid Jacobian"]
fn bench_pex_grid() -> Result<()> {
    exercise(25, &[1, 4, 8], 4, 16.)
}

#[test]
fn pex_blocked_refactor_matches_single_pivot_replay() -> Result<()> {
    let a = grid(10, 1.);
    let map = CscPattern::from_matrix(&a)?;
    let plan = HelixLu::newton_plan(&map.pattern)?;
    let mut lu = HelixLu::from_newton_plan(plan.clone(), 8);
    let mut replay = HelixLu::from_newton_plan(plan.clone(), 1);
    let stamp = |matrix: &Matrix| {
        let mut values = vec![0.; a.nnz()];
        for (bits, &slot) in matrix.value_bits().zip(&map.csr_to_csc) {
            values[slot] = f64::from_bits(bits);
        }
        values
    };
    let original = stamp(&a);
    let changed = stamp(&grid(10, 1.125));
    let mut sparse = changed.clone();
    let j = plan.perm[plan.root.start];
    let diag = map
        .pattern
        .column(j)
        .find(|&s| map.pattern.row_idx[s] == j)
        .unwrap();
    sparse[diag] += 0.125;
    lu.factor(&original)?;
    assert!(lu.batch.iter().any(|work| !work.slots.is_empty()));
    // Alternate broad panel passes with an isolated change inside the
    // dense root. No staged prefix may escape its group or its refactor.
    for values in [&changed, &sparse, &sparse, &original] {
        assert_eq!(lu.refactor(values)?, RefactorStatus::Reused);
        for (k, &(level, p)) in plan.position.iter().enumerate() {
            let (prev, cur) = replay.levels.split_at_mut(level);
            let panel = &mut cur[0][p / WIDTH];
            panel.numeric::<false>(p % WIDTH, prev, &plan.position, &lu.input, true, None);
            assert!(
                crate::sparse_lu::same_stamp(lu.column(k).values, panel.column(p % WIDTH).values),
                "column {k}"
            );
        }
    }
    assert_eq!(lu.stats().refactor_identity, 1);
    assert_eq!(lu.stats().refactor_partial, 3);
    Ok(())
}

// Two Newton tangents per trapezoidal step. Reuse the two-rail grid,
// with distributed wire and device capacitance to substrate.
fn transient_stamps(side: usize, count: usize) -> Result<(CscPattern, Vec<Vec<f64>>)> {
    let map = CscPattern::from_matrix(&grid(side, 1.))?;
    let mut stamps = Vec::new();
    for step in 0..=count {
        let h = (16 + (step / 2 * 17) % 37) as f64 * 32e-15;
        let g = grid(side, 1. + step as f64 / 1024.);
        let mut stamp = vec![0.; g.nnz()];
        for (bits, &s) in g.value_bits().zip(&map.csr_to_csc) {
            stamp[s] = f64::from_bits(bits);
        }
        for j in 0..g.dim() {
            let c = (10 + j % 13) as f64 * 1e-15;
            let d = map
                .pattern
                .column(j)
                .find(|&s| map.pattern.row_idx[s] == j)
                .unwrap();
            stamp[d] += (2. / h) * c;
        }
        stamps.push(stamp);
    }
    Ok((map.pattern, stamps))
}

fn transient_residual(a: &CscPattern, values: &[f64], x: &[f64], rhs: &[f64]) -> f64 {
    // Compensate the products and subtractions in original CSC order.
    let mut sum = rhs.to_vec();
    let mut tail = vec![0.; a.n];
    let mut scale: Vec<_> = rhs.iter().map(|b| b.abs()).collect();
    for (j, &v) in x.iter().enumerate() {
        for s in a.column(j) {
            let r = a.row_idx[s];
            let term = zams_lin::linear::subtract_product(&mut sum[r], &mut tail[r], values[s], v);
            scale[r] += term.abs();
        }
    }
    let mut worst = 0_f64;
    for i in 0..a.n {
        let residual = (sum[i] + tail[i]).abs();
        assert!(
            residual <= 1e-13 && residual <= 1e-13 * scale[i],
            "row {i}: {residual:e}"
        );
        worst = worst.max(residual);
    }
    worst
}

fn transient_pex(side: usize, count: usize, time: bool) -> Result<()> {
    use crate::sparse_lu::same_stamp;
    use std::sync::Arc;
    let (a, stamps) = transient_stamps(side, count)?;
    let plan = HelixLu::newton_plan(&a)?;
    // Give the ordinary cached scatter exactly the same matching, AMD
    // order, cache allowance, dirty propagation and worker budget.
    let matched = super::super::matching(&a)?;
    let order = (plan.perm.clone(), plan.block_ends.clone());
    let ordinary = Arc::new(super::Symbolic::build_panels(
        &a,
        &matched,
        super::hard_limit(&a),
        order,
        false,
    )?);
    let rhs: Vec<_> = (0..a.n).map(|i| (i % 37) as f64 * 1e-5 - 1.8e-4).collect();
    let mut work = vec![0.; a.n];
    let mut worst = 0_f64;
    let mut reference = HelixLu::from_newton_plan(ordinary.clone(), 1);
    let mut candidates = [1, 4, 8].map(|workers| HelixLu::from_newton_plan(plan.clone(), workers));
    for (step, values) in stamps.iter().enumerate() {
        reference.update_csc(step % 2, values)?;
        let mut expected = rhs.clone();
        reference.solve(&mut expected, &mut work);
        worst = worst.max(transient_residual(&a, values, &expected, &rhs));
        for lu in &mut candidates {
            lu.update_csc(step % 2, values)?;
            assert_eq!(lu.stats(), reference.stats());
            for k in 0..a.n {
                assert!(
                    same_stamp(lu.column(k).values, reference.column(k).values),
                    "{}T step {step}, column {k}",
                    lu.workers
                );
            }
            let mut x = rhs.clone();
            lu.solve(&mut x, &mut work);
            assert!(same_stamp(&x, &expected), "{}T step {step}", lu.workers);
        }
    }
    let stats = reference.stats();
    assert_eq!(stats.repivots, 0);
    assert_eq!(stats.refactor_partial, (count / 2) as u64);
    assert_eq!(stats.refactor_full, (count / 2) as u64);
    if time {
        eprintln!(
            "n={} nnz={} updates={count} residual_inf={worst:e} shape={:?}",
            a.n,
            a.row_idx.len(),
            reference.shape()
        );
        for mut lu in candidates {
            let mut baseline = HelixLu::from_newton_plan(ordinary.clone(), lu.workers);
            let measure = |lu: &mut HelixLu| -> Result<Duration> {
                lu.factor(&stamps[0])?;
                let start = Instant::now();
                for (i, values) in stamps[1..].iter().enumerate() {
                    lu.update_csc((i + 1) % 2, values)?;
                }
                let elapsed = start.elapsed();
                assert_eq!(lu.stats().repivots, 0);
                Ok(elapsed)
            };
            let mut before = [Duration::ZERO; 5];
            let mut after = before;
            for i in 0..5 {
                if i % 2 == 0 {
                    before[i] = measure(&mut baseline)?;
                    after[i] = measure(&mut lu)?;
                } else {
                    after[i] = measure(&mut lu)?;
                    before[i] = measure(&mut baseline)?;
                }
            }
            before.sort_unstable();
            after.sort_unstable();
            eprintln!(
                "{}T median {:?} -> {:?}, per update {:?} -> {:?}, {:.3}x",
                lu.workers,
                before[2],
                after[2],
                before[2] / count as u32,
                after[2] / count as u32,
                before[2].as_secs_f64() / after[2].as_secs_f64()
            );
        }
    }
    Ok(())
}

#[test]
fn transient_pex_factor_and_solve_bits() -> Result<()> {
    transient_pex(10, 4, false)
}

#[test]
#[ignore = "RC-PEX Newton updates, interleaved median of five"]
fn bench_transient_pex() -> Result<()> {
    transient_pex(10, 200, true)?;
    transient_pex(16, 10, true)
}
