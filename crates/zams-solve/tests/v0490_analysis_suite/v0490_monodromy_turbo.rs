//! On 106c1645 with this file in tests/ as a standalone target, build with
//! `cargo test --offline --locked --release -p zams-solve --test v0490_monodromy_turbo --no-run`.
//! Copy the reported executable outside the build tree. On the candidate set
//! MONODROMY_BASELINE to the absolute path of that copy and run
//! ```sh
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve \
//!     --test v0490_analysis_suite -- v0490_monodromy_turbo:: --ignored --nocapture
//! ```
use std::{f64::consts::TAU, path::Path, process::Command, time::Instant};
use zams_solve::{
    adjoint::GuardId,
    floquet::{
        AutonomousOrbit, AutonomousShooting, Boundary, ForcedOrbit, NoiseReadout, PeriodicOrbit,
        Shooting,
    },
    AnalyticWaveform, CircuitBuilder, Complex64, Config, Logic, Method, Mos1, MosType, Node,
    NonlinearCapacitor, Result, Simulator, Source, Switch, GROUND,
};

const T: f64 = 1. / 134_217_728.;
const REFERENCE_INTERVALS: usize = 64;

fn shooting(period: f64) -> Shooting {
    Shooting {
        period,
        max_newton: 12,
        atol: 1e-11,
        rtol: 1e-8,
    }
}

fn config(workers: usize, h: f64) -> Config {
    Config {
        method: Method::TrBdf2,
        initial_step: h,
        max_step: h,
        adaptive: false,
        osdi_workers: workers,
        ..Config::default()
    }
}

// A uniform distributed load exercises identical stage pencils. Adding a
// varactor changes the tangent along the orbit, including within a single step.
fn filter(workers: usize, intervals: usize, nonlinear: bool) -> Result<(Simulator, Node)> {
    let mut b = CircuitBuilder::new();
    let [input, tap, fb] = ["in", "tap", "fb"].map(|s| b.node(s));
    let h = T / intervals as f64;
    let wave = AnalyticWaveform::parse("sin", &[0.5, 0.3, T.recip()], h, T)?;
    b.named_voltage(
        "drive",
        input,
        GROUND,
        Source::Analytic(wave),
        Complex64::default(),
    )?;
    b.resistor(input, tap, 50.);
    if nonlinear {
        b.nonlinear_capacitor(NonlinearCapacitor::new(tap, GROUND, 2e-12, 4e-12));
    }
    let mut out = tap;
    for i in 0..if nonlinear { 5 } else { 24 } {
        let v = b.node(&format!("v{i}"));
        b.resistor(out, v, 30.);
        b.capacitor(v, GROUND, 0.5e-12);
        out = v;
    }
    b.named_voltage("sense", out, fb, Source::Dc(0.), Complex64::default())?;
    b.resistor(fb, GROUND, 2000.);
    b.vccs(tap, GROUND, fb, GROUND, 1e-4);
    Ok((
        Simulator::new(b.build()?, config(workers, h), vec![], true)?,
        tap,
    ))
}

fn tank(workers: usize, intervals: usize) -> Result<(Simulator, AutonomousShooting)> {
    let mut b = CircuitBuilder::new();
    let [x, y, rail, tail] = ["x", "y", "rail", "tail"].map(|s| b.node(s));
    b.voltage(rail, GROUND, Source::Dc(1.5));
    b.current(tail, GROUND, Source::Dc(1e-4));
    b.resistor(x, y, 8000.);
    for (d, g, sign) in [(x, y, -1.), (y, x, 1.)] {
        b.capacitor(d, GROUND, 1e-11);
        let i = b.inductor(d, rail, 1e-7);
        b.resistor(d, rail, 2e4);
        let mut m = Mos1::new(MosType::Nmos, d, g, tail, GROUND);
        m.lambda = 0.;
        b.mos1(m);
        b.ic(i, sign * 2e-3 - 5e-5);
        b.ic(d, 1.5);
    }
    b.ic(tail, 0.73);
    b.ic(rail, 1.5);
    let cfg = AutonomousShooting {
        shooting: shooting(TAU * 1e-9),
        intervals,
        probe: x,
        v_cross: 1.5,
        min_swing: 0.02,
        mesh_rtol: 0.005,
    };
    Ok((
        Simulator::new(
            b.build()?,
            config(workers, T / intervals as f64),
            vec![],
            false,
        )?,
        cfg,
    ))
}

fn relaxation(workers: usize, intervals: usize) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let [x, supply] = ["x", "supply"].map(|s| b.node(s));
    b.voltage(supply, GROUND, Source::Dc(1.));
    b.resistor(supply, x, 1.);
    b.capacitor(x, GROUND, 1.);
    b.ic(x, 0.5);
    b.switch(Switch {
        p: x,
        n: GROUND,
        control: Some((x, GROUND)),
        ron: 0.25,
        roff: 100.,
        threshold: 0.55,
        hysteresis: 0.15,
        on: false,
    });
    Simulator::new(
        b.build()?,
        config(workers, 1. / intervals as f64),
        vec![],
        false,
    )
}

fn samples<'a>(bits: &mut Vec<u64>, path: impl Iterator<Item = (f64, &'a [f64])>) {
    for (t, x) in path {
        bits.push(t.to_bits());
        bits.extend(x.iter().map(|v| v.to_bits()));
    }
}

fn complex(z: Complex64) -> [u64; 2] {
    [z.re.to_bits(), z.im.to_bits()]
}

const NAMES: [&str; 7] = [
    "forced", "PSTB", "varactor", "PAC/PXF", "tank", "phase", "Poincare",
];

#[track_caller]
fn assert_ppm(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-6 * expected.abs(),
        "got {actual:e}, expected {expected:e} within 1 ppm"
    );
}

#[track_caller]
fn assert_complex_ppm(actual: Complex64, re: f64, im: f64) {
    let expected = Complex64::new(re, im);
    assert!(
        (actual - expected).abs() <= 1e-6 * expected.abs(),
        "got {actual:?}, expected {expected:?} within 1 ppm"
    );
}

fn run(workers: usize, intervals: usize) -> Result<(Vec<u64>, [u128; 7])> {
    // Compare physical quantities on the 106c1645 reference mesh. Rounding
    // in libm (e.g. hypot in the Floquet spectrum) varies across platforms.
    let check_reference = intervals == REFERENCE_INTERVALS;
    let mut bits = Vec::new();
    let mut times = [0; 7];
    for nonlinear in [false, true] {
        let (sim, tap) = filter(workers, intervals, nonlinear)?;
        let start = Instant::now();
        let orbit = ForcedOrbit::shoot(&sim, shooting(T))?;
        times[2 * nonlinear as usize] = start.elapsed().as_nanos();
        assert!(orbit.closure_error() <= 1. && orbit.newton_iterations() > 0);
        bits.extend([
            orbit.newton_iterations() as u64,
            orbit.closure_error().to_bits(),
        ]);
        samples(&mut bits, orbit.samples());
        let hz = 0.125 / T;
        if nonlinear {
            let mut rhs = vec![Complex64::default(); sim.x.len()];
            rhs[tap.0] = Complex64::new(0.75, -0.5);
            let start = Instant::now();
            let point = orbit.pac(hz, &rhs, tap, 1)?;
            let table = orbit.pxf(hz, tap, &[-1, 0, 1])?;
            times[3] = start.elapsed().as_nanos();
            if check_reference {
                assert_ppm(orbit.samples().next().unwrap().1[tap.0], 0.4206843142);
                assert_complex_ppm(point.strobe, 32.92461774, -23.34093398);
                assert_complex_ppm(point.sideband, -0.9343506944, 2.818303695);
                // Drive and sense gains in input bands -1, 0, +1.
                let pxf = &table.points;
                assert_eq!(pxf.len(), 3);
                assert!(pxf.iter().all(|row| row.gains.len() == 2));
                assert_complex_ppm(pxf[0].gains[0], -7.52083994e-3, 5.49059148e-4);
                assert_complex_ppm(pxf[0].gains[1], -2.08298776e-4, -1.17437588e-5);
                assert_complex_ppm(pxf[1].gains[0], 0.9711341101, -0.03739267025);
                assert_complex_ppm(pxf[1].gains[1], 0.02707258355, -0.001545757384);
                assert_complex_ppm(pxf[2].gains[0], 7.32475696e-3, -5.26287837e-4);
                assert_complex_ppm(pxf[2].gains[1], 1.96378928e-4, -4.74928657e-5);
            }
            bits.extend(complex(point.strobe));
            bits.extend(complex(point.sideband));
            for row in table.points {
                bits.extend(row.gains.into_iter().flat_map(complex));
            }
        } else {
            let start = Instant::now();
            let report = orbit.pstb_with_workers(&[hz, 2. * hz], "sense", workers)?;
            times[1] = start.elapsed().as_nanos();
            assert!(report.complete);
            assert_eq!(report.multipliers.len(), sim.x.len());
            if check_reference {
                assert_ppm(orbit.samples().next().unwrap().1[tap.0], 0.4612035559);
                assert_complex_ppm(report.multipliers[0], 0.09700488920, 0.);
                assert_complex_ppm(report.multipliers[1], 5.21504132e-8, 0.);
                assert!(report.multipliers[2..].iter().all(|z| z.abs() <= 1e-12));
                let pstb = &report.points;
                assert_eq!(pstb.len(), 2);
                assert_complex_ppm(pstb[0].return_ratio, 0.003113775329, -0.001402908021);
                assert_complex_ppm(pstb[1].return_ratio, 0.002095985230, -0.002110381132);
            }
            bits.extend([report.products as u64, report.factor_nnz as u64]);
            bits.extend(report.multipliers.into_iter().flat_map(complex));
            for point in report.points {
                bits.extend(complex(point.return_ratio));
            }
        }
    }

    let (sim, cfg) = tank(workers, intervals)?;
    let start = Instant::now();
    let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
    times[4] = start.elapsed().as_nanos();
    assert!(orbit.closure_error <= 1. && orbit.newton_iterations > 0);
    bits.push(orbit.newton_iterations as u64);
    bits.extend([orbit.period, orbit.coarse_period, orbit.closure_error].map(f64::to_bits));
    samples(&mut bits, orbit.samples());
    let start = Instant::now();
    let norm = orbit.phase_normalization_error()?;
    let diffusion = orbit.phase_diffusion()?;
    times[5] = start.elapsed().as_nanos();
    if check_reference {
        assert_ppm(orbit.coarse_period, 6.296063392e-9);
        assert_ppm(orbit.period, 6.294222245e-9);
        assert_ppm(norm, 1.947453714e-4);
        assert_ppm(diffusion.c, 7.760148010e-19);
        assert_ppm(diffusion.f0_hz, 158875864.4);
    }
    bits.extend([norm, diffusion.c, diffusion.f0_hz].map(f64::to_bits));

    let sim = relaxation(workers, intervals)?;
    let start = Instant::now();
    let section = (GuardId::Switch(0), Logic::High);
    let event = PeriodicOrbit::shoot_events(&sim, shooting(1.), Some(section)).unwrap();
    let map = event.refined.monodromy(Boundary::Periodic).unwrap();
    let (dx, dt) = map.apply_with_time(&[1., -0.5, 0.25]).unwrap();
    times[6] = start.elapsed().as_nanos();
    if check_reference {
        assert_ppm(event.coarse.period, 0.8862445103);
        assert_ppm(event.refined.period, 0.8862828822);
        // The section fixes the only storage voltage. The state tangent
        // vanishes, but the return time still depends on the perturbation.
        for modes in [&event.multipliers, &event.refined_multipliers] {
            assert_eq!(modes.len(), sim.x.len());
            assert!(modes.iter().all(|z| z.abs() <= 1e-12));
        }
        assert_eq!(dx.len(), sim.x.len());
        assert!(dx.iter().all(|x| x.abs() <= 1e-12));
        assert_ppm(dt, 0.3999845956);
    }
    bits.push(event.newton_iterations as u64);
    for mesh in [&event.coarse, &event.refined] {
        bits.extend([mesh.period.to_bits(), mesh.closure_error.to_bits()]);
        samples(&mut bits, mesh.samples());
    }
    bits.extend(
        event
            .multipliers
            .into_iter()
            .chain(event.refined_multipliers)
            .flat_map(complex),
    );
    bits.extend(dx.into_iter().chain([dt]).map(f64::to_bits));
    Ok((bits, times))
}

#[test]
fn shooting_and_monodromy_are_bit_exact() -> Result<()> {
    let (bits, _) = run(1, REFERENCE_INTERVALS)?;
    // On each platform compare every word, including signed zeros and
    // both sides of each section landing, exactly across worker counts.
    for workers in [4, 8] {
        let (actual, _) = run(workers, REFERENCE_INTERVALS)?;
        assert_eq!(actual.len(), bits.len());
        for (i, (x, y)) in bits.iter().zip(actual).enumerate() {
            assert_eq!(*x, y, "{workers}T word {i}");
        }
    }
    let (mut driven, tap) = filter(1, 32, false)?;
    let (osc, cfg) = tank(1, 64)?;
    for period in [0., -T, f64::INFINITY, f64::NAN, f64::from_bits(1)] {
        assert!(ForcedOrbit::shoot(&driven, shooting(period)).is_err());
        let bad = AutonomousShooting {
            shooting: shooting(period),
            ..cfg
        };
        assert!(AutonomousOrbit::shoot(&osc, bad).is_err());
    }
    assert!(ForcedOrbit::shoot(&driven, shooting(T * 0.75)).is_err());
    let bad = AutonomousShooting {
        probe: tap,
        shooting: shooting(T),
        ..cfg
    };
    let err = AutonomousOrbit::shoot(&driven, bad).err().unwrap();
    assert!(err.to_string().contains("requires unforced"), "{err}");
    // Even without the budget check this source would prevent a huge replay.
    let oversized = AutonomousShooting {
        intervals: 10_000_000,
        ..bad
    };
    let err = AutonomousOrbit::shoot(&driven, oversized).err().unwrap();
    assert!(err.to_string().contains("memory budget"), "{err}");
    for bad in [
        AutonomousShooting {
            probe: GROUND,
            ..cfg
        },
        AutonomousShooting {
            v_cross: f64::NAN,
            ..cfg
        },
        AutonomousShooting {
            intervals: usize::MAX,
            ..cfg
        },
    ] {
        assert!(AutonomousOrbit::shoot(&osc, bad).is_err());
    }
    // Validate the public strobe before either a replay or drive continuation.
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        std::sync::Arc::make_mut(&mut driven.x)[tap.0] = x;
        let err = ForcedOrbit::shoot(&driven, shooting(T)).err().unwrap();
        assert!(err.to_string().contains("initial state"), "{err}");
    }
    driven.x = vec![0.].into();
    assert!(ForcedOrbit::shoot(&driven, shooting(T)).is_err());

    // Five BE steps exercise an odd sweep and a shortened last interval.
    // With almost no leakage Phi rounds to one and cannot certify decay.
    for resistance in [1., 1e17] {
        let mut b = CircuitBuilder::new();
        let x = b.node("storage");
        b.capacitor(x, GROUND, 1.);
        b.resistor(x, GROUND, resistance);
        let be = Config {
            method: Method::BackwardEuler,
            ..config(1, 0.24)
        };
        let sim = Simulator::new(b.build()?, be, vec![], false)?;
        let orbit = ForcedOrbit::shoot(&sim, shooting(1.))?;
        assert_eq!(orbit.samples().count(), 6);
        let mut phi = 1.;
        let mut left = 0.;
        for (t, _) in orbit.samples().skip(1) {
            let k = 1. / (t - left);
            phi = k * phi / (k + resistance.recip());
            left = t;
        }
        assert_eq!(orbit.leading_floquet()?[0].re.to_bits(), phi.to_bits());
        if resistance > 1. {
            assert_eq!(phi, 1.);
            let err = orbit
                .pnoise_devices(0.1, x, NoiseReadout::Sampled)
                .unwrap_err();
            assert!(err.to_string().contains("undecidable"), "{err}");
        }
    }
    Ok(())
}

// Run each half in a fresh process. Warm the worker pool, then time only solver
// calls on three new sets of circuits. Return every output word outside the timer.
fn sample(binary: &Path, workers: usize) -> ([u128; 8], String) {
    let output = Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .arg("v0490_monodromy_turbo::paired_release")
        .env("MONODROMY_WORKERS", workers.to_string())
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let mut fields = text
        .split_once("MONODROMY_SAMPLE ")
        .unwrap()
        .1
        .split_whitespace();
    let ns = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    (ns, fields.next().unwrap().to_owned())
}

#[test]
#[ignore = "paired release timings under /tmp/zams-bench.lock"]
fn paired_release() -> Result<()> {
    if let Ok(workers) = std::env::var("MONODROMY_WORKERS") {
        let workers = workers.parse().unwrap();
        let (reference, _) = run(workers, 256)?;
        let mut ns = [0; 7];
        for _ in 0..3 {
            let (bits, times) = run(workers, 256)?;
            assert!(bits == reference);
            for (total, t) in ns.iter_mut().zip(times) {
                *total += t;
            }
        }
        print!("MONODROMY_SAMPLE ");
        for t in ns {
            print!("{t} ");
        }
        print!("{} ", ns.iter().sum::<u128>());
        for x in reference {
            print!("{x:016x}");
        }
        println!();
        return Ok(());
    }

    let current = std::env::current_exe().unwrap();
    let baseline = std::env::var_os("MONODROMY_BASELINE").map(std::path::PathBuf::from);
    let mut reference = None;
    for workers in [1, 4, 8] {
        let Some(base) = &baseline else {
            let (ns, _) = sample(&current, workers);
            println!("{workers}T {NAMES:?} + total, ns {ns:?} (set MONODROMY_BASELINE to pair)");
            continue;
        };
        let mut pairs = Vec::new();
        for i in 0..7 {
            let mut binaries = [base, &current];
            if i % 2 == 1 {
                binaries.reverse();
            }
            let mut measurements = binaries.map(|exe| {
                let (ns, words) = sample(exe, workers);
                assert!(
                    reference.get_or_insert_with(|| words.clone()) == &words,
                    "{workers}T {exe:?}"
                );
                ns
            });
            if i % 2 == 1 {
                measurements.reverse();
            }
            pairs.push(measurements);
        }
        for (k, name) in NAMES.into_iter().chain(["total"]).enumerate() {
            let ratio = |[a, b]: &[[u128; 8]; 2]| a[k] as f64 / b[k] as f64;
            pairs.sort_by(|a, b| ratio(a).total_cmp(&ratio(b)));
            let median = &pairs[pairs.len() / 2];
            println!(
                "{workers}T {name} 3 solves, median of 7 pairs {} ns -> {} ns, {:.3}×",
                median[0][k],
                median[1][k],
                ratio(median)
            );
        }
    }
    Ok(())
}
