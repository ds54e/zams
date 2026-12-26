//! Driven harmonic balance including both verification grids and stability.
use std::time::{Duration, Instant};
use zams_solve::{
    AnalyticWaveform, Circuit, CircuitBuilder, GcroDr, GcroError, HarmonicBalance, HbKrylov,
    KrylovWork, Mos1, MosType, Result, Source, GROUND,
};

const RF: f64 = 1e9;
const SWITCH: f64 = 1048576.;
const COUPLED: HbKrylov = HbKrylov::GcroDr {
    bandwidth: 2,
    restart: 32,
    recycle: 1,
};

fn tone(dc: f64, peak: f64, hz: f64) -> Result<Source> {
    Ok(Source::Analytic(AnalyticWaveform::parse(
        "sin",
        &[dc, peak, hz],
        1e-12,
        1.,
    )?))
}

fn rectifier(dc: f64, peak: f64) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let input = b.node("pump");
    let out = b.node("out");
    b.voltage(input, GROUND, tone(dc, peak, SWITCH)?);
    b.capacitor(out, GROUND, 10e-12);
    b.resistor(out, GROUND, 1000.);
    b.diode(input, out, 1e-12, 0.025);
    b.build()
}

fn mixer() -> Result<Circuit> {
    // Homodyne shunt mixer. The 1.08 Vpp gate drive brings the channel
    // within 10 mV of pinch-off. Retain the MOS terminal charges and
    // connect the 1 kohm load through four sections of output metal.
    let mut b = CircuitBuilder::new();
    let gate = b.node("lo");
    let out = b.node("if");
    b.voltage(gate, GROUND, tone(1., 0.54, RF)?);
    b.capacitor(out, GROUND, 200e-15);
    let mut m = Mos1::new(MosType::Nmos, out, gate, GROUND, GROUND);
    m.vth = 0.45;
    m.kp = 0.01;
    m.lambda = 0.;
    b.mos1(m);
    b.current(GROUND, out, tone(0., 1e-6, RF)?);
    let mut tap = out;
    for _ in 0..4 {
        let next = b.private_node();
        b.resistor(tap, next, 2.);
        tap = next;
    }
    b.resistor(tap, GROUND, 1000.);
    b.build()
}

fn bits(h: &HarmonicBalance) -> Vec<u64> {
    h.harmonics
        .iter()
        .flatten()
        .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
        .collect()
}

fn compare(a: &HarmonicBalance, b: &HarmonicBalance) -> f64 {
    assert_eq!(a.frequency_hz, b.frequency_hz);
    assert_eq!(a.fft_size, b.fft_size);
    assert_eq!(a.harmonics.len(), b.harmonics.len());
    let mut max = 0_f64;
    for (x, y) in a.harmonics.iter().zip(&b.harmonics) {
        assert_eq!(x.len(), y.len());
        for (&p, &q) in x.iter().zip(y) {
            let error = (p - q).abs();
            assert!(error < 1e-10, "{p:?} vs {q:?} error {error:e}");
            max = max.max(error);
        }
    }
    max
}

fn products(work: &[KrylovWork]) -> usize {
    work.iter().map(|w| w.matvecs).sum()
}

#[test]
fn coupled_newton_matches_default_and_cuts_products() -> Result<()> {
    for (c, hz) in [(rectifier(0.8, 0.5)?, SWITCH), (mixer()?, RF)] {
        c.set_osdi_workers(1);
        let (cx, count) = c.harmonic_balance_counted(hz, 31)?;
        let (baseline, plain) = c.harmonic_balance_krylov(hz, 31, HbKrylov::Standard)?;
        assert_eq!(count, plain.len());
        assert_eq!(bits(&cx), bits(&baseline));
        let (fast, work) = c.harmonic_balance_krylov(hz, 31, COUPLED)?;
        let error = compare(&cx, &fast);
        let iterations = |w: &[KrylovWork]| w.iter().map(|s| s.iterations).sum::<usize>();
        eprintln!(
            "{hz} Hz, iterations {} -> {}, matvecs {} -> {}, max error {error:e}",
            iterations(&plain),
            iterations(&work),
            products(&plain),
            products(&work)
        );
        assert!(2 * products(&work) <= products(&plain));
        assert!(2 * iterations(&work) <= iterations(&plain));
        assert!(work.iter().any(|w| w.recycled > 0));
        assert!(work.iter().all(|w| !w.fallback));
        if hz == SWITCH {
            // Recover the junction voltage at opposite crests. The
            // differential conductance must span at least three decades.
            let junction = |quarter: usize| {
                fast.harmonics
                    .iter()
                    .enumerate()
                    .map(|(h, x)| {
                        let v = x[0] - x[1];
                        if h == 0 {
                            v.re
                        } else {
                            2. * [v.re, -v.im, -v.re, v.im][h * quarter % 4]
                        }
                    })
                    .sum::<f64>()
            };
            assert!(junction(1) - junction(3) > 0.025 * 1000_f64.ln());
        } else {
            assert!(fast.harmonics[0][1].re.abs() > 1e-4);
        }
        for workers in [4, 8] {
            c.set_osdi_workers(workers);
            let (parallel, trace) = c.harmonic_balance_krylov(hz, 31, COUPLED)?;
            assert_eq!(bits(&fast), bits(&parallel));
            assert_eq!(work, trace);
        }
    }
    Ok(())
}

#[test]
fn cross_newton_recycling_saves_products_including_refresh() -> Result<()> {
    // Hold the right inverse, tolerance and restart dimension fixed.
    // Count only matched subsequent corrections that actually inherited
    // the selected slow subspace from their preceding Newton step.
    let c = mixer()?;
    c.set_osdi_workers(1);
    let run = |recycle| {
        c.harmonic_balance_krylov(
            RF,
            31,
            HbKrylov::GcroDr {
                bandwidth: 0,
                restart: 14,
                recycle,
            },
        )
    };
    let (a, plain) = run(0)?;
    let (b, recycled) = run(4)?;
    compare(&a, &b);
    assert_eq!(plain.len(), recycled.len());
    assert!(recycled.iter().chain(&plain).all(|s| !s.fallback));
    assert!(recycled.iter().any(|s| s.restarts > 0));
    let (mut original, mut saved, mut steps) = (0, 0, 0);
    for (p, r) in plain.iter().zip(&recycled) {
        assert_eq!(r.matvecs, r.recycled + r.iterations + r.restarts + 1);
        if r.recycled >= 4 {
            original += p.matvecs;
            saved += r.matvecs;
            steps += 1;
        }
    }
    eprintln!("{steps} later corrections, {original} -> {saved} products");
    assert!(steps >= 2 && saved < original);
    assert!(products(&recycled) < products(&plain));
    for workers in [4, 8] {
        c.set_osdi_workers(workers);
        let (parallel, work) = run(4)?;
        assert_eq!(bits(&b), bits(&parallel));
        assert_eq!(work, recycled);
    }
    Ok(())
}

#[test]
fn tridiagonal_and_short_restart_recovery() -> Result<()> {
    let c = rectifier(1.1, 0.45)?;
    let a = c.harmonic_balance(SWITCH, 15)?;
    for (bandwidth, restart) in [(1, 32), (0, 2)] {
        let (b, work) = c.harmonic_balance_krylov(
            SWITCH,
            15,
            HbKrylov::GcroDr {
                bandwidth,
                restart,
                recycle: 1,
            },
        )?;
        compare(&a, &b);
        assert_eq!(work.iter().any(|w| w.fallback), restart == 2);
    }
    Ok(())
}

#[test]
fn wall_time_of_complete_verified_solves() -> Result<()> {
    // Alternate order after warming both paths. Compare medians in release
    // to avoid a fixed hardware threshold or an isolated scheduler delay.
    let cases = [(rectifier(0.8, 0.5)?, SWITCH), (mixer()?, RF)];
    for (c, _) in &cases {
        c.set_osdi_workers(1);
    }
    let time = |method| -> Result<Duration> {
        let start = Instant::now();
        for (c, hz) in &cases {
            std::hint::black_box(c.harmonic_balance_krylov(*hz, 31, method)?);
        }
        Ok(start.elapsed())
    };
    let methods = [HbKrylov::Standard, COUPLED];
    let mut times = [Vec::new(), Vec::new()];
    for i in 0..10 {
        for j in [i % 2, 1 - i % 2] {
            let dt = time(methods[j])?;
            if i > 0 {
                times[j].push(dt);
            }
        }
    }
    let [base, fast] = times.map(|mut v| {
        v.sort_unstable();
        v[v.len() / 2]
    });
    eprintln!("Verified rectifier + mixer, median {base:?} -> {fast:?}");
    if !cfg!(debug_assertions) {
        assert!(fast < base, "median {base:?} -> {fast:?}");
    }
    Ok(())
}

#[test]
fn rejects_bad_systems_and_false_arnoldi_convergence() {
    use GcroError::*;
    let mut solver = GcroDr::new(4, 1);
    let b = [1., -2., 3., 4.];
    assert_eq!(
        solver.solve(&b, 1e-10, 0, |_, _| unreachable!()),
        Err(IterationLimit)
    );
    assert_eq!(
        solver.solve(&[f64::NAN], 1e-10, 4, |_, _| unreachable!()),
        Err(NonFinite)
    );
    assert_eq!(solver.solve(&b, 1e-10, 4, |_, y| y.fill(0.)), Err(Singular));
    assert_eq!(
        solver.solve(&b, 1e-10, 4, |_, y| y.fill(f64::INFINITY)),
        Err(NonFinite)
    );
    // The Arnoldi column claims an identity operator. A fresh product on
    // the proposed answer exposes a completely wrong residual.
    let mut calls = 0;
    assert_eq!(
        solver.solve(&b, 1e-10, 1, |x, y| {
            calls += 1;
            if calls == 1 {
                y.copy_from_slice(x);
            } else {
                y.fill(0.);
            }
        }),
        Err(IterationLimit)
    );
    assert_eq!(calls, 2);
    assert_eq!(
        GcroDr::new(1, 0).solve(&[1., 0.], 1e-10, 4, |x, y| {
            y[0] = -x[1];
            y[1] = x[0];
        }),
        Err(Stagnation)
    );
    // Unresolved mode in a nearly rank-deficient two-equation system.
    assert!(solver
        .solve(&[1., -1.], 1e-12, 4, |x, y| {
            y[0] = x[0] + x[1];
            y[1] = x[0] + (1. + f64::EPSILON) * x[1];
        })
        .is_err());
    assert_eq!(
        GcroDr::new(2, 2).solve(&b, 1e-10, 10, |_, _| unreachable!()),
        Err(InvalidParameters)
    );
}

#[test]
fn deflated_restarts_and_changing_operator() {
    // Two small complex conjugate eigenvalues and a cluster away from zero.
    // Vary both the right-hand side and the operator in the next solve.
    let mut recycled = GcroDr::new(10, 2);
    for step in [0., 0.0001] {
        let b: Vec<_> = (0..40)
            .map(|i| (1. + step * i as f64) / (i + 1) as f64)
            .collect();
        let apply = |x: &[f64], y: &mut [f64]| {
            y[0] = (0.01 + step) * x[0] - 0.003 * x[1];
            y[1] = 0.003 * x[0] + (0.01 + step) * x[1];
            for i in 2..x.len() {
                y[i] = (1. + i as f64 / 40. + step) * x[i];
            }
        };
        let mut calls = 0;
        let x = recycled
            .solve(&b, 1e-11, 250, |x, y| {
                calls += 1;
                apply(x, y);
            })
            .unwrap();
        let work = recycled.work();
        assert_eq!(calls, work.matvecs);
        assert!(work.restarts > 0);
        assert_eq!(calls, work.recycled + work.iterations + work.restarts + 1);
        let mut ax = vec![0.; b.len()];
        apply(&x, &mut ax);
        let r = ax.iter().zip(&b).map(|(a, b)| (a - b).powi(2)).sum::<f64>();
        assert!((r / b.iter().map(|b| b * b).sum::<f64>()).sqrt() <= 1e-11);
        if step != 0. {
            assert_eq!(work.recycled, 2);
            let mut plain = GcroDr::new(10, 0);
            plain.solve(&b, 1e-11, 500, apply).unwrap();
            assert!(work.matvecs < plain.work().matvecs);
        }
    }
}

#[test]
fn smallest_harmonic_ritz_direction_solves_next_rhs_by_projection() {
    // In the non-invariant basis V = [b, A b] with b = (1,1,1),
    // (A V)' (A V) = [[21,73],[73,273]] and (A V)' V = [[7,21],[21,73]].
    // The smaller harmonic root of 70 t^2 - 378 t + 404 determines
    // the direction retained after exactly two Arnoldi steps.
    let diag = [1., 2., 4.];
    let apply = |x: &[f64], y: &mut [f64]| {
        for ((y, x), d) in y.iter_mut().zip(x).zip(diag) {
            *y = x * d;
        }
    };
    let mut solver = GcroDr::new(2, 1);
    solver.solve(&[1.; 3], 0.25, 2, apply).unwrap();
    assert_eq!(solver.work().iterations, 2);
    let t = (378. - (378_f64.powi(2) - 4. * 70. * 404.).sqrt()) / 140.;
    let expected = diag.map(|d| 73. - 21. * t + (7. * t - 21.) * d);
    let mut rhs = [0.; 3];
    apply(&expected, &mut rhs);
    let x = solver.solve(&rhs, 1e-12, 2, apply).unwrap();
    assert_eq!(solver.work().recycled, 1);
    assert_eq!(solver.work().iterations, 0);
    assert_eq!(solver.work().matvecs, 2);
    for (a, b) in x.into_iter().zip(expected) {
        assert!((a - b).abs() < 1e-11);
    }
}
