//! Live nonlinear RC stamps, with Helix's own incremental refactor as the baseline.
use std::time::{Duration, Instant};
use zams_solve::sparse_lu::{
    stale_lu_gmres::{L2kConfig, L2kEpochKey, L2kOutcome, L2kReport, L2kSolver, L2kStats},
    CscPattern, HelixLu, RefactorStatus,
};
use zams_solve::Result;

const K: f64 = 1e11; // 10 ps backward Euler
const STEPS: usize = 15;
const DEVICES: usize = 48;

fn epoch() -> L2kEpochKey {
    L2kEpochKey {
        lu_instance_id: 17,
        factor_gen: 1,
        topo_gen: 9,
        k_bits: K.to_bits(),
        order: 1,
        gmin_bits: 1e-12_f64.to_bits(),
        temp_bits: 300_f64.to_bits(),
    }
}

struct Pex {
    pattern: CscPattern,
    passive: Vec<f64>,
    history: Vec<f64>,
    diodes: Vec<(usize, usize)>,
}

impl Pex {
    fn new(side: usize) -> Result<Self> {
        let n = side.pow(3);
        let mut stamps = Vec::new();
        let mut history = vec![0.; n];
        let previous = |i: usize| 0.55 + (i * 13 % 97) as f64 * 0.001;
        for i in 0..n {
            let ground = K * (32 + i % 29) as f64 * 1e-15;
            stamps.push((i, i, ground + 1e-12));
            history[i] += ground * previous(i);

            // Stamp G + kC in both KCL rows, including the history current
            // of each coupling capacitor. The z links are vertical vias.
            let mut link = |j: usize, g: f64, c: f64| {
                let y = g + K * c;
                stamps.extend([(i, i, y), (i, j, -y), (j, i, -y), (j, j, y)]);
                let current = K * c * (previous(i) - previous(j));
                history[i] += current;
                history[j] -= current;
            };
            let x = i % side;
            let y = i / side % side;
            if x + 1 < side {
                link(i + 1, 0.040, 6e-15);
            }
            if y + 1 < side {
                link(i + side, 0.030, 4e-15);
            }
            if i + side * side < n {
                link(i + side * side, 0.020, 2e-15);
                // Fringe capacitance to adjacent tracks on the next layer.
                if x + 1 < side {
                    link(i + side * side + 1, 0., 0.9e-15);
                }
                if y + 1 < side {
                    link(i + side * side + side, 0., 0.8e-15);
                }
            }
            if x + 1 < side && y + 1 < side {
                link(i + side + 1, 0., 1.5e-15);
            }
        }
        let (pattern, passive) = CscPattern::try_from_triplets::<true>(n, &stamps)?;
        let diodes = (0..DEVICES)
            .map(|j| {
                let i = (n / 2 + j * 1543) % n;
                let slots = pattern.col_ptr[i]..pattern.col_ptr[i + 1];
                let diag = slots.start + pattern.row_idx[slots].binary_search(&i).unwrap();
                (i, diag)
            })
            .collect();
        Ok(Self {
            pattern,
            passive,
            history,
            diodes,
        })
    }

    fn linearize(&self, bias: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let mut a = self.passive.clone();
        let mut b = self.history.clone();
        for (j, &(i, diag)) in self.diodes.iter().enumerate() {
            let is = (1.5 + (j % 7) as f64 * 0.1) * 1e-15;
            let v = bias[i];
            let ie = is * (v / 0.026).exp();
            let g = ie / 0.026;
            a[diag] += g;
            b[i] += g * v - (ie - is);
        }
        (a, b)
    }
}

// Independent check in unscaled coordinates. The PEX rows are well above
// the underflow range, so no small-denominator guard is needed here.
fn check_live(p: &CscPattern, a: &[f64], b: &[f64], x: &[f64]) {
    let mut r = b.to_vec();
    let mut scale: Vec<_> = b.iter().map(|v| v.abs()).collect();
    for (j, &v) in x.iter().enumerate() {
        for s in p.col_ptr[j]..p.col_ptr[j + 1] {
            let i = p.row_idx[s];
            r[i] = (-a[s]).mul_add(v, r[i]);
            scale[i] += (a[s] * v).abs();
        }
    }
    for (i, (res, den)) in r.iter().zip(scale).enumerate() {
        assert!(
            res.abs() / den <= 1e-10,
            "row {i} residual {res:e} scale {den:e}"
        );
    }
}

fn max_error(x: &[f64], expected: &[f64]) -> f64 {
    assert_eq!(x.len(), expected.len());
    x.iter().zip(expected).fold(0_f64, |worst, (v, w)| {
        assert!(v.is_finite() && w.is_finite());
        worst.max((v - w).abs())
    })
}

fn newton_sequence(side: usize) -> Result<()> {
    let mesh = Pex::new(side)?;
    let p = &mesh.pattern;
    let mut bias = vec![0.52; p.n];
    let (a0, b0) = mesh.linearize(&bias);
    let mut direct = HelixLu::analyze(p, &a0, 1)?;
    let mut solver = L2kSolver::analyze(p, &a0, 1, L2kConfig::default())?;
    let mut work = vec![0.; p.n];
    let mut x = vec![0.; p.n];
    let mut reference = b0.clone();
    direct.factor(&a0)?;
    direct.solve(&mut reference, &mut work);
    let seed = solver.solve(epoch(), &a0, &b0, &mut x)?;
    assert_eq!(seed.outcome, L2kOutcome::DirectSeed);
    assert!(seed.omega <= 1e-10);
    assert_eq!(x, reference);
    let stats = direct.stats();
    let fill = stats.nnz_l + stats.nnz_u + stats.nnz_off_block - p.n;
    eprintln!("{} nodes, {} CSC entries, {fill} LU entries", p.n, a0.len());
    assert!(fill >= 1_000_000);
    let (mut full, mut stale) = (Duration::ZERO, Duration::ZERO);
    let (mut worst_omega, mut worst_error) = (0_f64, 0_f64);
    let mut iterations = 0;
    let mut previous = a0;
    for _ in 0..STEPS {
        // Use the reference trajectory to supply identical nonlinear stamps.
        for &(i, _) in &mesh.diodes {
            bias[i] += 0.25 * (reference[i] - bias[i]);
        }
        let (a, b) = mesh.linearize(&bias);
        let changed = a.iter().zip(&previous).filter(|(u, v)| u != v).count();
        assert_eq!(changed, DEVICES);
        let start = Instant::now();
        let status = direct.refactor(&a)?;
        reference.copy_from_slice(&b);
        direct.solve(&mut reference, &mut work);
        full += start.elapsed();
        assert_eq!(status, RefactorStatus::Reused);

        let start = Instant::now();
        let report = solver.solve(epoch(), &a, &b, &mut x)?;
        stale += start.elapsed();
        assert_eq!(report.outcome, L2kOutcome::CertifiedHit);
        assert!(report.omega <= 1e-10 && report.iterations > 0);
        iterations += report.iterations;
        worst_omega = worst_omega.max(report.omega);
        check_live(p, &a, &b, &x);
        worst_error = worst_error.max(max_error(&x, &reference));
        previous = a;
    }
    assert_eq!(direct.stats().refactor_calls, STEPS as u64);
    assert_eq!(direct.stats().refactor_identity, 0);
    assert_eq!(
        solver.stats(),
        L2kStats {
            hits: STEPS as u64,
            fallbacks: 0
        }
    );
    assert_eq!(solver.lu_stats().factor_calls, 1);
    assert_eq!(solver.lu_stats().refactor_calls, 0);
    let speedup = full.as_secs_f64() / stale.as_secs_f64();
    eprintln!("{STEPS} steps, {iterations} Arnoldi iterations, direct {full:?}, L2-K {stale:?}, {speedup:.2}x, maximum omega {worst_omega:e}, maximum |dx| {worst_error:e}");
    assert!(worst_error < 1e-11);
    if !cfg!(debug_assertions) {
        assert!(
            speedup >= 2.,
            "release speedup {speedup:.2}x on {} nodes",
            p.n
        );
    }
    Ok(())
}

#[test]
fn high_fill_3d_newton_sequence() -> Result<()> {
    newton_sequence(16)?;
    newton_sequence(20)
}

struct Step {
    report: L2kReport,
    bits: Vec<u64>,
}

fn switched_sequence(mesh: &Pex, workers: usize) -> Result<Vec<Step>> {
    let p = &mesh.pattern;
    let mut bias = vec![0.52; p.n];
    let (a0, _) = mesh.linearize(&bias);
    let config = L2kConfig::default();
    let mut solver = L2kSolver::analyze(p, &a0, workers, config)?;
    let mut trace = Vec::new();
    let mut x = vec![0.; p.n];
    let mut record = |report: L2kReport, x: &[f64]| {
        assert!(report.omega <= 1e-10);
        trace.push(Step {
            report,
            bits: x.iter().map(|v| v.to_bits()).collect(),
        });
    };
    for step in 0..=STEPS {
        let (a, b) = mesh.linearize(&bias);
        let report = solver.solve(epoch(), &a, &b, &mut x)?;
        if step == 0 {
            assert_eq!(report.outcome, L2kOutcome::DirectSeed);
        } else {
            assert_eq!(report.outcome, L2kOutcome::CertifiedHit);
        }
        record(report, &x);
        for &(i, _) in &mesh.diodes {
            bias[i] += 0.25 * (x[i] - bias[i]);
        }
    }

    // Close many different shunts at once. Manufacture b for a known
    // voltage vector so the forward error is independent of either solver.
    let mut a = mesh.passive.clone();
    let mut b = vec![0.; p.n];
    let exact: Vec<_> = (0..p.n).map(|i| 0.25 + (i % 23) as f64 / 64.).collect();
    for (j, &v) in exact.iter().enumerate() {
        for s in p.col_ptr[j]..p.col_ptr[j + 1] {
            let i = p.row_idx[s];
            if i == j && j % 3 != 0 {
                a[s] += 0.02 * (1 + j % 127) as f64;
            }
            b[i] += a[s] * v;
        }
    }
    let before = solver.stats();
    let report = solver.solve(epoch(), &a, &b, &mut x)?;
    assert_eq!(report.outcome, L2kOutcome::DirectRefactorFallback);
    assert_eq!(report.iterations, config.max_iters);
    assert_eq!(solver.stats().hits, before.hits);
    assert_eq!(solver.stats().fallbacks, 1);
    assert_eq!(solver.lu_stats().refactor_calls, 1);
    let error = max_error(&x, &exact);
    if workers == 1 {
        eprintln!(
            "{} nodes, fallback after {} iterations, maximum |dx| {error:e}",
            p.n, report.iterations
        );
    }
    assert!(error < 1e-13);
    check_live(p, &a, &b, &x);
    record(report, &x);

    // Reusing the new direct factor with a different RHS takes one step.
    b.reverse();
    let report = solver.solve(epoch(), &a, &b, &mut x)?;
    assert_eq!(report.outcome, L2kOutcome::CertifiedHit);
    assert_eq!(report.iterations, 1);
    assert_eq!(solver.stats().hits, STEPS as u64 + 1);
    assert_eq!(solver.stats().fallbacks, 1);
    check_live(p, &a, &b, &x);
    record(report, &x);
    Ok(trace)
}

#[test]
fn strong_switch_fallback_and_recovery_are_bit_exact_across_workers() -> Result<()> {
    for side in [16, 20] {
        let mesh = Pex::new(side)?;
        let serial = switched_sequence(&mesh, 1)?;
        for workers in [4, 8] {
            let parallel = switched_sequence(&mesh, workers)?;
            assert_eq!(parallel.len(), serial.len());
            for (step, (a, b)) in serial.iter().zip(parallel).enumerate() {
                assert_eq!(a.report.outcome, b.report.outcome);
                assert_eq!(a.report.iterations, b.report.iterations);
                assert_eq!(a.report.omega.to_bits(), b.report.omega.to_bits());
                for (i, (&x, y)) in a.bits.iter().zip(b.bits).enumerate() {
                    assert_eq!(x, y, "{side}^3, {workers} workers, step {step}, row {i}");
                }
            }
        }
    }
    Ok(())
}

#[test]
fn every_epoch_field_and_checkpoint_boundary_forces_a_fresh_factor() -> Result<()> {
    let mesh = Pex::new(4)?;
    let p = &mesh.pattern;
    let (a, b) = mesh.linearize(&vec![0.55; p.n]);
    let mut solver = L2kSolver::analyze(p, &a, 1, L2kConfig::default())?;
    let mut x = vec![0.; p.n];
    let key = epoch();
    let mut seed = |solver: &mut L2kSolver<'_>, k| -> Result<()> {
        let calls = solver.lu_stats().factor_calls;
        let report = solver.solve(k, &a, &b, &mut x)?;
        assert_eq!(report.outcome, L2kOutcome::DirectSeed);
        assert_eq!(report.iterations, 0);
        assert_eq!(solver.lu_stats().factor_calls, calls + 1);
        assert_eq!(solver.frozen_key(), Some(k));
        Ok(())
    };
    seed(&mut solver, key)?;
    for changed in [
        L2kEpochKey {
            lu_instance_id: key.lu_instance_id + 1,
            ..key
        },
        L2kEpochKey {
            factor_gen: key.factor_gen + 1,
            ..key
        },
        L2kEpochKey {
            topo_gen: key.topo_gen + 1,
            ..key
        },
        L2kEpochKey {
            k_bits: key.k_bits ^ 1,
            ..key
        },
        L2kEpochKey { order: 2, ..key },
        L2kEpochKey {
            gmin_bits: key.gmin_bits ^ 1,
            ..key
        },
        L2kEpochKey {
            temp_bits: key.temp_bits ^ 1,
            ..key
        },
    ] {
        seed(&mut solver, changed)?;
        seed(&mut solver, key)?;
    }
    for event in [
        L2kSolver::on_checkpoint, // capture
        L2kSolver::on_checkpoint, // restore
        L2kSolver::on_rollback,
        L2kSolver::on_repivot,
    ] {
        event(&mut solver);
        assert_eq!(solver.frozen_key(), None);
        seed(&mut solver, key)?;
    }
    assert_eq!(solver.stats(), L2kStats::default());
    Ok(())
}
