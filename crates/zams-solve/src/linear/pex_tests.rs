use super::*;
use crate::sparse_lu::same_stamp;

// Grounded layers with different conductances along the three axes.
fn mesh(side: usize) -> Matrix {
    let mut a = Matrix::new(side.pow(3));
    for i in 0..a.dim() {
        a.add(i, i, 0.5);
        for (stride, g) in [(1, 1.), (side, 0.5), (side * side, 0.25)] {
            if !(i / stride).is_multiple_of(side) {
                let j = i - stride;
                a.add(i, i, g);
                a.add(j, j, g);
                a.add(i, j, -g);
                a.add(j, i, -g);
            }
        }
    }
    a.freeze();
    a
}

fn epoch() -> u64 {
    WORKERS.with_borrow(|pool| pool.shared.epoch.load(Ordering::Relaxed))
}

#[test]
fn sparse_analysis_and_checked_solve_bits() -> Result<()> {
    let a = mesh(18);
    let b: Vec<_> = (0..a.dim()).map(|i| (i % 37) as f64 / 32. - 0.5).collect();
    let run = |workers| -> Result<_> {
        let mut f = Factorization {
            factors: Factors::Direct(Lu::sparse(&a, workers)?),
            metrics: Metrics::default(),
            workers,
        };
        let (x, metrics) = f.solve_checked(&a, &b)?;
        assert!(!metrics.sparse_fallback);
        let lu = f.sparse_numeric().unwrap();
        assert_eq!(lu.workers, workers);
        let mut packed = Vec::new();
        lu.pack(&mut packed);

        // Isolate HELIX's numeric reload from the parallel gather and solve.
        // This mesh has enough full CSC chunks to use all eight lanes.
        WORKERS.take();
        assert_eq!(lu.backend.refactor(&lu.values)?, RefactorStatus::Reused);
        assert_eq!(WORKERS.with_borrow(|p| p.helpers.len() + 1), workers);
        Ok((packed, x))
    };
    let (packed, x) = run(1)?;
    for workers in [4, 8] {
        let (other, y) = run(workers)?;
        assert!(same_stamp(&packed, &other), "{workers}T packed factors");
        assert!(same_stamp(&x, &y), "{workers}T checked solution");
    }
    Ok(())
}

#[test]
fn packed_gather_checks_both_coordinates_and_preserves_bits() -> Result<()> {
    let mut a = mesh(16);
    let mut f = Factorization::with_workers(&a, &Backend::Sparse, 4)?;
    let lu = f.sparse_numeric().unwrap();
    assert_eq!(lu.workers, 4);
    assert!(same_stamp(&lu.values, &Csc::from(&a).values));

    // Cross the partial column refresh limit, leaving a non-aligned suffix.
    lu.certify_column_maxima();
    assert!(lu.backend.can_refresh_columns());
    for i in 0..a.dim() {
        a.add(i, i, 0.125);
    }
    assert!(lu.update_linear(&a)?);
    assert!(same_stamp(&lu.values, &Csc::from(&a).values));

    // A new diagonal in the first chunk can be copied even when the last
    // chunk rejects a coordinate. It must not certify the old factor.
    a.add(0, 0, 0.125);
    let mut invalid = a.clone();
    invalid.entries_mut().last_mut().unwrap().0 = a.dim() - 3;
    assert!(lu.refactor(&invalid).is_err());
    assert!(!lu.backend.is_valid());
    assert!(!lu.same_values(&a));
    assert!(lu.update_linear(&a)?);
    assert!(lu.same_values(&a));

    a.unpack();
    let before = epoch();
    lu.load(&a)?;
    assert_eq!(epoch(), before);
    a.freeze();

    for (i, (_, v)) in a.entries_mut().iter_mut().enumerate() {
        *v = if i % CHUNK_CSC == 0 { -0. } else { i as f64 };
    }
    let expected = Csc::from(&a).values;
    let mut moved = a.clone();
    Arc::make_mut(&mut moved.flat.as_mut().unwrap().offsets)[1] -= 1;
    let mut replaced = a.clone();
    replaced.entries_mut().last_mut().unwrap().0 = a.dim() - 3;
    let mut outside = a.clone();
    outside.entries_mut()[CHUNK_CSC].0 = a.dim();
    for workers in [1, 4, 8, 1] {
        lu.set_workers(workers);
        lu.values.fill(f64::NAN);
        let before = epoch();
        lu.load(&a)?;
        assert_eq!(epoch() != before, workers > 1);
        assert!(same_stamp(&lu.values, &expected));
        for invalid in [&moved, &replaced, &outside] {
            assert!(lu.load(invalid).is_err());
        }
    }
    assert!(f.refactor_auto(&replaced, 1, 4).is_none());
    Ok(())
}

fn exercise(side: usize, repeats: usize) -> Result<()> {
    let a = mesh(side);
    let mut changed = a.clone();
    for i in (0..a.dim()).step_by(37) {
        changed.add(i, i, 0.125);
    }
    let plan = NewtonPlan::analyze_with_ordering(&a, OrderingPolicy::AutoPex)?;
    let b: Vec<_> = (0..a.dim()).map(|i| (i % 37) as f64 / 32. - 0.5).collect();
    let mut reference = [None, None];
    for workers in [1, 4, 8] {
        let mut f = Factorization::from_newton_plan(&a, workers, &plan);
        let lu = f.sparse_numeric().unwrap();
        lu.factor(&a)?;
        let shape = lu.shape().unwrap();
        assert!(shape.root_width >= 256 && shape.root_flops_pct >= 25.);
        let mut refactor = Duration::ZERO;
        let mut solve = Duration::ZERO;
        for step in 0..=repeats {
            let stamp = step % 2;
            let matrix = [&a, &changed][stamp];
            if step > 0 {
                let before = epoch();
                let start = Instant::now();
                let status = f.sparse_numeric().unwrap().refactor(matrix)?;
                refactor += start.elapsed();
                assert_eq!(status, RefactorStatus::Reused);
                assert_eq!(epoch() != before, workers > 1);
            }
            let before = epoch();
            let start = Instant::now();
            let (mut x, _) = f.solve_checked(matrix, &b)?;
            solve += start.elapsed();
            if step == repeats {
                // Caching the check must leave the solve's parallelism unchanged.
                let after = epoch();
                assert!(same_stamp(&x, &f.solve_checked(matrix, &b)?.0));
                assert_eq!(epoch() != after, after != before);
            }
            let (eta, relative) = matrix.ldl_residual(&x, &b, 1);
            assert!(eta <= BACKWARD_LIMIT && relative <= RELATIVE_LIMIT);
            f.sparse_numeric().unwrap().pack(&mut x);
            let expected = reference[stamp].get_or_insert_with(|| x.clone());
            assert!(same_stamp(&x, expected), "{workers}T step {step}");
        }
        eprintln!(
            "{workers}T n={} nnz={} root={} share={:.1}% refactor={:?} solve={:?}",
            a.dim(),
            a.nnz(),
            shape.root_width,
            shape.root_flops_pct,
            refactor / repeats as u32,
            solve / (repeats + 1) as u32,
        );
    }
    Ok(())
}

#[test]
fn auto_pex_row_solve_and_refactor_bits() -> Result<()> {
    exercise(16, 1)
}

#[test]
#[ignore = "release timing of alternating AutoPex stamps"]
fn bench_auto_pex() -> Result<()> {
    exercise(20, 6)
}
