//! Nonlinear backward-Euler replays on a three-dimensional extracted RC grid.
#![cfg(feature = "legacy-islands")]

use std::time::{Duration, Instant};
use zams_solve::{
    d1_speculative::{D1Config, D1Outcome, D1Report, D1SpeculativeController, D1Stats, D1Step},
    determinism_cert::{CertRun, CertVerdict, IsaTier, Preset},
    sparse_lu::{
        stale_lu_gmres::{L2kConfig, L2kEpochKey},
        woodbury_telemetry::{WoodburyEpochKey, WoodburyMeasurements, WoodburyShadowTelemetry},
        CscPattern, HelixLu,
    },
    Result,
};

const DT: f64 = 10e-12;
const KEY: L2kEpochKey = L2kEpochKey {
    lu_instance_id: 17,
    factor_gen: 1,
    topo_gen: 9,
    k_bits: (1. / DT).to_bits(),
    order: 1,
    gmin_bits: 1e-12_f64.to_bits(),
    temp_bits: 300.15_f64.to_bits(),
};

fn step<'a>(values: &'a [f64], rhs: &'a [f64]) -> D1Step<'a> {
    D1Step {
        key: KEY,
        values,
        rhs,
        cx: None,
        measurements: None,
    }
}

struct Pex {
    pattern: CscPattern,
    passive: Vec<f64>,
    cap: Vec<f64>,
    coupling: Vec<(usize, usize, f64)>,
    drains: Vec<(usize, usize)>,
}

impl Pex {
    fn new(side: usize) -> Result<Self> {
        let n = side.pow(3);
        let mut stamps = Vec::new();
        let mut coupling = Vec::new();
        let cap: Vec<_> = (0..n).map(|i| (32 + i % 23) as f64 * 1e-15 / DT).collect();
        for (i, &c) in cap.iter().enumerate() {
            // Distributed driver, substrate capacitance and gmin.
            stamps.push((i, i, 0.003 + c + 1e-12));
            let mut link = |j: usize, g: f64, farads: f64| {
                let y = g + farads / DT;
                stamps.extend([(i, i, y), (i, j, -y), (j, i, -y), (j, j, y)]);
                coupling.push((i, j, farads / DT));
            };
            let x = i % side;
            let y = i / side % side;
            if x + 1 < side {
                link(i + 1, 0.04, 6e-15);
            }
            if y + 1 < side {
                link(i + side, 0.03, 4e-15);
            }
            if i + side * side < n {
                link(i + side * side, 0.02, 2e-15);
                if x + 1 < side {
                    link(i + side * side + 1, 0., 0.9e-15);
                }
                if y + 1 < side {
                    link(i + side * side + side, 0., 0.8e-15);
                }
            }
        }
        let (pattern, passive) = CscPattern::try_from_triplets::<true>(n, &stamps)?;
        let drains = (0..160)
            .map(|j| {
                let i = (j * 1543) % n;
                let slots = pattern.col_ptr[i]..pattern.col_ptr[i + 1];
                let diag = slots.start + pattern.row_idx[slots].binary_search(&i).unwrap();
                (i, diag)
            })
            .collect();
        Ok(Self {
            pattern,
            passive,
            cap,
            coupling,
            drains,
        })
    }

    fn history(&self, last: &[f64], supply: f64) -> Vec<f64> {
        let mut rhs: Vec<_> = last
            .iter()
            .zip(&self.cap)
            .map(|(v, c)| c * v + 0.003 * supply)
            .collect();
        for &(i, j, c) in &self.coupling {
            let current = c * (last[i] - last[j]);
            rhs[i] += current;
            rhs[j] -= current;
        }
        rhs
    }

    fn stamp(&self, history: &[f64], bias: &[f64], switched: bool) -> (Vec<f64>, Vec<f64>) {
        let mut a = self.passive.clone();
        let mut b = history.to_vec();
        for (j, &(i, slot)) in self.drains.iter().enumerate() {
            let v = bias[i];
            let (current, g) = if j >= 128 {
                let is = (1 + j % 4) as f64 * 1e-15;
                let ie = is * (v / 0.026).exp();
                (ie - is, ie / 0.026)
            } else if switched {
                // Parallel NMOS pull-downs, square law up to saturation.
                let k = 1.5 + (j % 17) as f64 * 0.2;
                let overdrive = 0.6 + (j % 23) as f64 * 0.04;
                let u = v.min(overdrive);
                (k * u * (overdrive - 0.5 * u), k * (overdrive - u))
            } else {
                continue;
            };
            a[slot] += g;
            b[i] += g * v - current;
        }
        (a, b)
    }
}

struct Trace {
    times: Vec<f64>,
    wave: Vec<f64>,
    solutions: Vec<Vec<f64>>,
    elapsed: Duration,
}

impl Trace {
    fn run<'a>(&'a self, threads: usize, preset: Preset, binary_id: &'a str) -> CertRun<'a> {
        let edge = self
            .wave
            .windows(2)
            .position(|v| v[0] > 0.25 && v[1] <= 0.25)
            .unwrap();
        let fraction = (self.wave[edge] - 0.25) / (self.wave[edge] - self.wave[edge + 1]);
        CertRun {
            preset,
            threads,
            binary_id,
            isa: IsaTier::compiled(),
            times: &self.times,
            waveform: &self.wave,
            spec_seconds: self.times[edge] + fraction * DT,
        }
    }
}

fn trajectory(
    mesh: &Pex,
    mut solve: impl FnMut(&[f64], &[f64], &mut [f64]) -> Result<()>,
) -> Result<Trace> {
    let mut trace = Trace {
        times: vec![0.],
        wave: vec![0.50],
        solutions: Vec::new(),
        elapsed: Duration::ZERO,
    };
    let mut x = vec![0.50; mesh.pattern.n];
    // Each run feeds back its own voltages into the capacitor history
    // and into every subsequent diode and MOS linearization.
    for sample in 1..=9 {
        let history = mesh.history(&x, 0.51 + sample as f64 * 0.008);
        let mut bias = x.clone();
        let iterations = if sample == 5 { 6 } else { 3 };
        for _ in 0..iterations {
            let (a, b) = mesh.stamp(&history, &bias, sample >= 5);
            let start = Instant::now();
            solve(&a, &b, &mut x)?;
            trace.elapsed += start.elapsed();
            check_live(&mesh.pattern, &a, &b, &x);
            trace.solutions.push(x.clone());
            // Limit an overshoot at turn-on to ground for the next stamp.
            for (v, &new) in bias.iter_mut().zip(&x) {
                *v = new.max(0.);
            }
        }
        trace.times.push(sample as f64 * DT);
        trace.wave.push(x[0]);
    }
    Ok(trace)
}

fn check_live(p: &CscPattern, a: &[f64], b: &[f64], x: &[f64]) {
    let mut residual = b.to_vec();
    let mut scale: Vec<_> = b.iter().map(|v| v.abs()).collect();
    for (j, &v) in x.iter().enumerate() {
        for s in p.col_ptr[j]..p.col_ptr[j + 1] {
            let i = p.row_idx[s];
            residual[i] = (-a[s]).mul_add(v, residual[i]);
            scale[i] += (a[s] * v).abs();
        }
    }
    for (i, (r, den)) in residual.iter().zip(scale).enumerate() {
        assert!(
            den.is_finite() && r.abs() <= 1e-10 * den,
            "live row {i}: {r:e} / {den:e}"
        );
    }
}

fn max_error(x: &[f64], y: &[f64]) -> f64 {
    assert_eq!(x.len(), y.len());
    x.iter().zip(y).fold(0_f64, |err, (a, b)| {
        assert!(a.is_finite() && b.is_finite());
        err.max((a - b).abs())
    })
}

fn check_regimes(trace: &Trace, cx: &Trace, steps: &[(D1Report, D1Stats)], cfg: D1Config) {
    use D1Outcome::*;
    assert_eq!(steps.len(), 30);
    let mut worst = 0_f64;
    let mut shock = 0_f64;
    let mut iterations = 0_u64;
    let mut omega = 0_f64;
    for (i, &(r, stats)) in steps.iter().enumerate() {
        let err = max_error(&trace.solutions[i], &cx.solutions[i]);
        worst = worst.max(err);
        if (12..17).contains(&i) {
            shock = shock.max(err);
        }
        assert!(r.omega.is_finite() && r.omega <= 1e-10);
        assert!(err < 1e-11, "step {i}, |dx| {err:e}");
        iterations += r.iterations as u64;
        omega = omega.max(r.omega);
        assert_eq!(
            (stats.gmres_iterations, stats.max_omega),
            (iterations, omega)
        );
        assert_eq!(stats.certified_hits + stats.direct_refactors, i as u64 + 1);
        assert!(!stats.d1_certificate_ok);
    }
    assert!(shock < 1e-13, "switching error {shock:e}");
    let quiet = steps[11].1;
    assert_eq!(steps[0].0.outcome, DirectSeed);
    assert!(quiet.certified_hits >= 10 && quiet.direct_refactors <= 2);
    assert_eq!(quiet.fallbacks, 0);
    for &(r, _) in &steps[1..12] {
        assert!(r.active_fraction > 0. && r.active_fraction < 0.02);
    }
    for &(r, stats) in &steps[12..17] {
        assert_eq!(stats.certified_hits, quiet.certified_hits);
        if r.outcome == Fallback {
            assert_eq!(r.iterations, cfg.l2k.max_iters);
        } else {
            assert_eq!(r.outcome, Cooldown);
            assert_eq!(r.iterations, 0);
        }
    }
    assert_eq!(steps[13].1.consecutive_fallbacks, 2);
    assert_eq!(steps[13].1.cooldown_remaining, cfg.cooldown_steps);
    assert_eq!(steps[16].1.cooldown_remaining, 0);
    for &(r, _) in &steps[17..] {
        assert_eq!(r.outcome, CertifiedHit);
        assert!(r.iterations > 0);
    }
    let stats = steps[29].1;
    assert_eq!(stats.fallbacks, 2);
    assert_eq!(stats.cooldown_bypasses, cfg.cooldown_steps as u64);
    assert_eq!(stats.consecutive_hits, 13);
    eprintln!(
        "direct {:?}, ax {:?}, {:.2}x, max |dx| {worst:e}, shock {shock:e}",
        cx.elapsed,
        trace.elapsed,
        cx.elapsed.as_secs_f64() / trace.elapsed.as_secs_f64()
    );
}

#[test]
fn switched_3d_newton_replay() -> Result<()> {
    let mesh = Pex::new(14)?;
    let p = &mesh.pattern;
    let mut lu = HelixLu::analyze(p, &mesh.passive, 1)?;
    let mut work = vec![0.; p.n];
    let cx = trajectory(&mesh, |a, b, x| {
        if lu.stats().factor_calls == 0 {
            lu.factor(a)?;
        } else {
            lu.refactor(a)?;
        }
        x.copy_from_slice(b);
        lu.solve(x, &mut work);
        Ok(())
    })?;
    assert_eq!(lu.stats().refactor_calls, 29);
    // Exceed the compact-factor cutoff that forces single-worker sweeps.
    let fill = lu.stats().nnz_l + lu.stats().nnz_u - p.n;
    assert!(fill > 65_536);

    let cfg = D1Config {
        l2k: L2kConfig {
            max_iters: 8,
            ..Default::default()
        },
        ..Default::default()
    };
    let mut traces: Vec<Trace> = Vec::new();
    let mut serial = Vec::new();
    let mut last = None;
    for workers in [1, 4, 8] {
        let mut solver = D1SpeculativeController::analyze(p, &mesh.passive, workers, cfg)?;
        let mut steps = Vec::new();
        let trace = trajectory(&mesh, |a, b, x| {
            let r = solver.solve(step(a, b), x)?;
            steps.push((r, solver.stats()));
            Ok(())
        })?;
        let lu_stats = solver.lu_stats();
        assert_eq!(lu_stats.refactor_calls, 2);
        assert_eq!(
            solver.stats().direct_refactors,
            lu_stats.factor_calls + lu_stats.refactor_calls
        );
        if workers == 1 {
            check_regimes(&trace, &cx, &steps, cfg);
            let cost = cfg.direct_cost as f64;
            let stats = solver.stats();
            let modeled = stats.direct_refactors as f64 * cost + stats.gmres_iterations as f64;
            assert_eq!(solver.estimated_work_factor(), Some(30. * cost / modeled));
            serial = steps;
        } else {
            assert_eq!(steps, serial);
            for (a, b) in steps.iter().zip(&serial) {
                assert_eq!(a.0.omega.to_bits(), b.0.omega.to_bits());
            }
            for (a, b) in trace.solutions.iter().zip(&traces[0].solutions) {
                assert!(a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()));
            }
        }
        traces.push(trace);
        last = Some(solver);
    }

    let binary = std::env::current_exe().unwrap();
    let id = binary.to_string_lossy();
    let mut runs = [0, 1, 2].map(|i| traces[i].run([1, 4, 8][i], Preset::Ax, &id));
    let reference = [cx.run(1, Preset::Cx, &id)];
    let mut solver = last.unwrap();
    let cert = solver.certify_replay(&runs, &reference);
    assert_eq!(cert.verdict, CertVerdict::Pass);
    assert_eq!(cert.max_ulp_diff, 0);
    assert!(solver.stats().d1_certificate_ok);
    eprintln!(
        "{} nodes, {fill} LU slots, {:?}, D1 {cert:?}",
        p.n,
        solver.stats()
    );
    runs[1].spec_seconds = runs[1].spec_seconds.next_up();
    assert_ne!(
        solver.certify_replay(&runs, &reference).verdict,
        CertVerdict::Pass
    );
    assert!(!solver.stats().d1_certificate_ok);
    let mut x = vec![0.; p.n];
    assert_eq!(
        solver
            .solve(step(&mesh.passive, &vec![1.; p.n]), &mut x)?
            .outcome,
        D1Outcome::DirectSeed
    );
    Ok(())
}

#[test]
fn high_flip_ratio_matches_shadow_and_starts_a_fixed_window() -> Result<()> {
    use D1Outcome::*;
    let (p, a) = CscPattern::try_from_triplets::<false>(2, &[(0, 0, 1.), (1, 1, 1.)])?;
    let cfg = D1Config {
        max_active_fraction: 1.,
        ..Default::default()
    };
    let mut solver = D1SpeculativeController::analyze(&p, &a, 1, cfg)?;
    let mut shadow = WoodburyShadowTelemetry::default();
    let key = WoodburyEpochKey {
        lu_instance_id: KEY.lu_instance_id,
        factor_gen: KEY.factor_gen,
        topo_gen: KEY.topo_gen,
        k_bits: KEY.k_bits,
        order: KEY.order,
        gmin_bits: KEY.gmin_bits,
        temp_bits: KEY.temp_bits,
    };
    let probes = WoodburyMeasurements {
        k_bar: 3.,
        kappa_k: 0.75,
        sigma_v: 0.,
        n_s: 1,
        c_s: 1.,
        c_solve: 1.,
    };
    let mut x = [0.; 2];
    // The rank, row union and mean beta all vary. With fixed probe
    // costs, G crosses the threshold on the fifth stamp only.
    for (values, outcome) in [
        ([1., 1.], DirectSeed),
        ([2., 1.], CertifiedHit),
        ([1., 2.], CertifiedHit),
        ([2., 2.], CertifiedHit),
        ([3., 3.], PolicyBypass),
    ] {
        let mut live = step(&values, &[1., 2.]);
        live.measurements = Some(probes);
        let obs = shadow.observe(key, &p, &values, &[], live.measurements)?;
        let r = solver.solve(live, &mut x)?;
        assert_eq!(r.active_fraction, obs.rows.len() as f64 / 2.);
        assert_eq!(r.flip_ratio, obs.epoch.flip_ratio());
        assert_eq!(r.outcome, outcome);
        if outcome == PolicyBypass {
            assert!(r.flip_ratio.unwrap() > cfg.max_flip_ratio);
            assert_eq!(r.iterations, 0);
            assert_eq!(solver.epoch().unwrap().m, 1);
        } else {
            let epoch = solver.epoch().unwrap();
            assert_eq!(epoch.m, obs.epoch.m);
            assert_eq!(epoch.r_union, obs.epoch.r_union);
            assert_eq!(epoch.beta, obs.epoch.beta);
        }
    }
    let live = step(&[3., 3.], &[1., 2.]);
    for remaining in (0..cfg.cooldown_steps).rev() {
        let r = solver.solve(live, &mut x)?;
        assert_eq!((r.outcome, r.iterations), (Cooldown, 0));
        assert_eq!(solver.stats().cooldown_remaining, remaining);
    }
    assert_eq!(solver.stats().fallbacks, 0);
    assert_eq!(solver.stats().certified_hits, 3);
    assert_eq!(solver.solve(live, &mut x)?.outcome, CertifiedHit);
    let invalid = WoodburyMeasurements {
        k_bar: f64::NAN,
        ..probes
    };
    let bad = D1Step {
        measurements: Some(invalid),
        ..live
    };
    assert_eq!(solver.solve(bad, &mut x)?.outcome, PolicyBypass);
    assert_eq!(solver.stats().certified_hits, 4);
    assert_eq!(solver.stats().cooldown_remaining, cfg.cooldown_steps);
    solver.on_rollback();
    assert_eq!(solver.stats().cooldown_remaining, 0);
    assert_eq!(solver.solve(live, &mut x)?.outcome, DirectSeed);
    Ok(())
}

#[test]
fn widespread_shunt_jump_bypasses_krylov_for_known_voltages() -> Result<()> {
    let mesh = Pex::new(8)?;
    let p = &mesh.pattern;
    let mut solver = D1SpeculativeController::analyze(p, &mesh.passive, 1, D1Config::default())?;
    let mut x = vec![0.; p.n];
    let mut rhs = vec![0.; p.n];
    solver.solve(step(&mesh.passive, &rhs), &mut x)?;
    let exact: Vec<_> = (0..p.n).map(|i| 0.25 + (i % 7) as f64 / 32.).collect();
    let mut a = mesh.passive.clone();
    for (j, &v) in exact.iter().enumerate() {
        for s in p.col_ptr[j]..p.col_ptr[j + 1] {
            let i = p.row_idx[s];
            if i == j && i % 2 == 0 {
                a[s] += 0.1 * (1 + i % 59) as f64;
            }
            rhs[i] += a[s] * v;
        }
    }
    let r = solver.solve(step(&a, &rhs), &mut x)?;
    assert_eq!((r.outcome, r.iterations), (D1Outcome::PolicyBypass, 0));
    assert_eq!(r.active_fraction, 0.5);
    assert_eq!(solver.stats().certified_hits, 0);
    assert!(max_error(&x, &exact) < 1e-13);
    check_live(p, &a, &rhs, &x);
    Ok(())
}

#[test]
fn every_epoch_field_and_checkpoint_boundary_retires_the_factor() -> Result<()> {
    use D1Outcome::*;
    let (p, a) = CscPattern::try_from_triplets::<false>(1, &[(0, 0, 2.)])?;
    let mut solver = D1SpeculativeController::analyze(&p, &a, 1, D1Config::default())?;
    let live = step(&a, &[1.]);
    let mut x = [0.];
    let mut seed = |s: &mut D1SpeculativeController<'_>, key| -> Result<()> {
        let calls = s.lu_stats().factor_calls;
        let r = s.solve(D1Step { key, ..live }, &mut x)?;
        assert_eq!((r.outcome, r.iterations), (DirectSeed, 0));
        assert_eq!(s.lu_stats().factor_calls, calls + 1);
        assert_eq!(x, [0.5]);
        Ok(())
    };
    seed(&mut solver, KEY)?;
    for key in [
        L2kEpochKey {
            lu_instance_id: 18,
            ..KEY
        },
        L2kEpochKey {
            factor_gen: 2,
            ..KEY
        },
        L2kEpochKey {
            topo_gen: 10,
            ..KEY
        },
        L2kEpochKey {
            k_bits: KEY.k_bits ^ 1,
            ..KEY
        },
        L2kEpochKey { order: 2, ..KEY },
        L2kEpochKey {
            gmin_bits: KEY.gmin_bits ^ 1,
            ..KEY
        },
        L2kEpochKey {
            temp_bits: KEY.temp_bits ^ 1,
            ..KEY
        },
    ] {
        seed(&mut solver, key)?;
        seed(&mut solver, KEY)?;
    }
    for event in [
        D1SpeculativeController::on_checkpoint,
        D1SpeculativeController::on_rollback,
        D1SpeculativeController::on_repivot,
    ] {
        event(&mut solver);
        seed(&mut solver, KEY)?;
    }
    assert_eq!(solver.stats().certified_hits, 0);
    assert_eq!(solver.stats().fallbacks, 0);
    assert_eq!(solver.solve(live, &mut x)?.outcome, CertifiedHit);
    Ok(())
}

#[test]
fn automatic_repivot_and_failed_live_certificate_never_seed_a_hit() -> Result<()> {
    use D1Outcome::*;
    let (p, a) = CscPattern::try_from_triplets::<false>(
        2,
        &[(0, 0, 1.), (1, 0, 0.), (0, 1, 0.), (1, 1, 1.)],
    )?;
    let cfg = D1Config {
        max_active_fraction: 1.,
        l2k: L2kConfig {
            max_iters: 1,
            ..Default::default()
        },
        ..Default::default()
    };
    let mut solver = D1SpeculativeController::analyze(&p, &a, 1, cfg)?;
    let mut x = [0.; 2];
    let seed = step(&a, &[1., 0.]);
    solver.solve(seed, &mut x)?;
    // The old pivot is zero. The first Arnoldi direction is orthogonal to b.
    let mut swap = step(&[0., 1., 1., 0.], seed.rhs);
    swap.cx = Some(&[0., 1.]);
    assert_eq!(solver.solve(swap, &mut x)?.outcome, Fallback);
    assert_eq!(x, [0., 1.]);
    assert!(solver.lu_stats().repivots > 0);
    assert!(solver.epoch().is_none());
    assert_eq!(solver.solve(seed, &mut x)?.outcome, DirectSeed);
    assert_eq!(solver.stats().certified_hits, 0);

    // round(1/3) fails the compensated live test even after refactoring.
    let cfg = D1Config {
        l2k: L2kConfig {
            omega_tol: 1e-30,
            ..cfg.l2k
        },
        ..cfg
    };
    let mut solver = D1SpeculativeController::analyze(&p, &a, 1, cfg)?;
    solver.solve(seed, &mut x)?;
    let live = step(&[3., 0., 0., 1.], seed.rhs);
    assert!(solver.solve(live, &mut x).is_err());
    assert_eq!(x, [1., 0.]);
    assert!(solver.epoch().is_none());
    assert_eq!(solver.stats().fallbacks, 1);
    assert_eq!(solver.stats().direct_refactors, 2);
    assert_eq!(solver.solve(seed, &mut x)?.outcome, DirectSeed);
    Ok(())
}
