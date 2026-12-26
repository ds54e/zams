//! Run this same test target on 8f8bfa2fa9c6 and the candidate in release mode.
//! Alternate the two executables with --ignored --nocapture --test-threads=1.
//! Each sample includes fresh meshes, stability checks and cold noise caches.
//! For example, with the two release test executables saved as base and new,
//! run both orders and compare matching worker counts (set PSS_DUMP_BITS=1
//! to compare the complete output vectors across revisions as well).
//! ```sh
//! for exe in base new new base; do
//!     ./"$exe" --ignored --nocapture --test-threads=1
//! done
//! ```
use std::{
    f64::consts::TAU,
    time::{Duration, Instant},
};
use zams_solve::{
    floquet::{AutonomousOrbit, AutonomousShooting, ForcedOrbit, NoiseReadout, Shooting},
    AnalyticWaveform, CircuitBuilder, Complex64, Config, Method, Mos1, MosType, Node, Result,
    Simulator, Source, GROUND,
};

fn shooting(period: f64) -> Shooting {
    Shooting {
        period,
        max_newton: 12,
        atol: 1e-11,
        rtol: 1e-8,
    }
}

// Two-tone switched MOS mixer with an RC output filter and feedback probe.
fn mixer(workers: usize, steps: usize) -> Result<(Simulator, Shooting, Node)> {
    let mut b = CircuitBuilder::new();
    let [lo, rf, input, out, fb] = ["lo", "rf", "in", "out", "fb"].map(|s| b.node(s));
    let f = 134_217_728.;
    let period = 1. / f;
    let h = period / steps as f64;
    for (node, args) in [(lo, [0.65, 0.55, f]), (rf, [0.15, 0.05, 2. * f])] {
        b.voltage(
            node,
            GROUND,
            Source::Analytic(AnalyticWaveform::parse("sin", &args, h, period)?),
        );
    }
    b.resistor(rf, input, 50.);
    let mut sw = Mos1::new(MosType::Nmos, out, lo, input, GROUND);
    sw.w = 40e-6;
    sw.kf = 1e-25;
    b.mos1(sw);
    b.resistor(out, GROUND, 2e3);
    b.capacitor(out, GROUND, 1e-12);
    let mut prev = out;
    for j in 0..6 {
        let v = b.node(&format!("rc{j}"));
        b.resistor(prev, v, 250.);
        b.capacitor(v, GROUND, (1. + j as f64) * 0.1e-12);
        prev = v;
    }
    b.named_voltage("probe", prev, fb, Source::Dc(0.), Complex64::default())?;
    b.resistor(fb, GROUND, 10e3);
    b.vccs(out, GROUND, fb, GROUND, 2e-4);
    let sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::TrBdf2,
            initial_step: h,
            max_step: h,
            adaptive: false,
            osdi_workers: workers,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    Ok((sim, shooting(period), out))
}

// Cross-coupled differential LC oscillator. Seed the rising crossing from
// the tank currents and let the two shooting meshes correct the period.
fn oscillator(workers: usize, intervals: usize) -> Result<(Simulator, AutonomousShooting)> {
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
        m.kf = 1e-25;
        b.mos1(m);
        b.ic(i, sign * 2e-3 - 5e-5);
        b.ic(d, 1.5);
    }
    b.ic(tail, 0.73);
    b.ic(rail, 1.5);
    let sim = Simulator::new(
        b.build()?,
        Config {
            osdi_workers: workers,
            ..Config::default()
        },
        vec![],
        false,
    )?;
    Ok((
        sim,
        AutonomousShooting {
            shooting: shooting(TAU * 1e-9),
            intervals,
            probe: x,
            v_cross: 1.5,
            min_swing: 0.02,
            mesh_rtol: 0.005,
        },
    ))
}

fn samples<'a>(bits: &mut Vec<u64>, path: impl Iterator<Item = (f64, &'a [f64])>) {
    for (t, x) in path {
        bits.push(t.to_bits());
        bits.extend(x.iter().map(|v| v.to_bits()));
    }
}

// The release predates the batched API. Compiling this target against it
// selects the scalar loop below. On the candidate the inherent method wins,
// and the same loop serves as an independent reference for reordered offsets.
trait ScalarSweep {
    fn model_noise_sweep(
        &self,
        grid: &[f64],
        probe: (Node, Node),
        readout: NoiseReadout,
        flicker: bool,
    ) -> Result<Vec<f64>>;
}

impl ScalarSweep for ForcedOrbit {
    fn model_noise_sweep(
        &self,
        grid: &[f64],
        probe: (Node, Node),
        readout: NoiseReadout,
        flicker: bool,
    ) -> Result<Vec<f64>> {
        grid.iter()
            .map(|&f| self.model_noise(f, probe, readout, flicker))
            .collect()
    }
}

fn run(workers: usize, steps: usize, count: usize) -> Result<(Vec<u64>, [Duration; 6])> {
    // Allow 1 ppm against each mesh's 8f8bfa2fa9c6 results across libm
    // versions. The worker comparisons still cover every bit on this host.
    let check = |name: &str, value: f64, at_64: f64, at_256: f64| {
        let expected = match steps {
            64 => at_64,
            256 => at_256,
            _ => panic!("missing reference for {steps} steps"),
        };
        assert!(
            (value / expected - 1.).abs() < 1e-6,
            "{name} was {value}, expected {expected}"
        );
    };
    let mut bits = Vec::new();
    let grid: Vec<_> = (1..=count).map(|k| k as f64 * 1.25e6).collect();
    let (sim, cfg, out) = mixer(workers, steps)?;
    let start = Instant::now();
    let orbit = ForcedOrbit::shoot(&sim, cfg)?;
    let forced = start.elapsed();
    assert!(orbit.closure_error() <= 1.);
    bits.extend([
        orbit.newton_iterations() as u64,
        orbit.closure_error().to_bits(),
    ]);
    samples(&mut bits, orbit.samples());

    let start = Instant::now();
    let spectrum =
        orbit.model_noise_sweep(&grid, (out, GROUND), NoiseReadout::TimeAverage, true)?;
    let noise = start.elapsed();
    assert_eq!(spectrum.len(), grid.len());
    check(
        "mixer PSD",
        spectrum[0],
        1.628_633_468e-16,
        1.628_837_193e-16,
    );
    for psd in spectrum {
        assert!(psd > 0.);
        bits.push(psd.to_bits());
    }
    let start = Instant::now();
    let report = orbit.pstb_with_workers(&grid, "probe", workers)?;
    let pstb = start.elapsed();
    assert_eq!(report.points.len(), count);
    let gain = report.points[0].return_ratio.abs();
    check("loop gain", gain, 0.142_111_533, 0.142_115_572);
    bits.extend([
        report.complete as u64,
        report.products as u64,
        report.factor_nnz as u64,
        report.max_omega_h.to_bits(),
    ]);
    for point in report.points {
        bits.extend(
            [
                point.frequency_hz,
                point.return_ratio.re,
                point.return_ratio.im,
            ]
            .map(f64::to_bits),
        );
    }
    for z in report.multipliers {
        bits.extend([z.re, z.im].map(f64::to_bits));
    }
    bits.extend(report.residuals.into_iter().map(f64::to_bits));

    let (sim, cfg) = oscillator(workers, steps)?;
    let start = Instant::now();
    let vco = AutonomousOrbit::shoot(&sim, cfg)?;
    let autonomous = start.elapsed();
    assert!(vco.closure_error <= 1.);
    check(
        "LC period (s)",
        vco.period,
        6.294_222_245e-9,
        6.293_647_205e-9,
    );
    bits.push(vco.newton_iterations as u64);
    bits.extend([vco.period, vco.coarse_period, vco.closure_error].map(f64::to_bits));
    samples(&mut bits, vco.samples());
    let start = Instant::now();
    bits.push(vco.phase_normalization_error()?.to_bits());
    let floquet = start.elapsed();
    let start = Instant::now();
    for &hz in &grid {
        let point = vco.phase_noise_at(hz * 0.01)?;
        assert!(point.flicker_phase_psd > 0.);
        if hz == grid[0] {
            check(
                "phase PSD",
                point.phase_psd,
                5.366_272_904e-10,
                5.363_639_650e-10,
            );
        }
        bits.extend(
            [point.phase_psd, point.flicker_phase_psd, point.l_dbc_per_hz].map(f64::to_bits),
        );
    }
    let phase = start.elapsed();
    Ok((bits, [forced, noise, pstb, autonomous, floquet, phase]))
}

fn digest(bits: &[u64]) -> u64 {
    bits.iter().fold(0xcbf29ce484222325, |h, x| {
        (h ^ x).wrapping_mul(0x100000001b3)
    })
}

fn compare(reference: &[u64], actual: &[u64], workers: usize) {
    assert_eq!(reference.len(), actual.len());
    for (i, (&a, &b)) in reference.iter().zip(actual).enumerate() {
        assert_eq!(a, b, "1T vs {workers}T at word {i}");
    }
}

fn dump(bits: &[u64]) {
    if std::env::var_os("PSS_DUMP_BITS").is_some() {
        println!("output {bits:016x?}");
    }
}

#[test]
fn shooting_noise_stability_and_phase_are_bit_exact() -> Result<()> {
    let (bits, _) = run(1, 64, 8)?;
    dump(&bits);
    // Compare every sample, both closure reports, the full Tian and multiplier
    // vectors, timing normalization and all three phase-noise fields.
    for workers in [4, 8] {
        compare(&bits, &run(workers, 64, 8)?.0, workers);
    }

    // Straddle several harmonics, including rows outside the first cached
    // window. Check both the ordering and the error for a singular 1/f band.
    let (sim, cfg, out) = mixer(8, 64)?;
    let orbit = ForcedOrbit::shoot(&sim, cfg)?;
    let probe = (out, GROUND);
    let readout = NoiseReadout::TimeAverage;
    let grid = [0.12, 4.25, 0.12, 19.5, 1.125].map(|x| x / cfg.period);
    let expected = ScalarSweep::model_noise_sweep(&orbit, &grid, probe, readout, true)?;
    let points = orbit.model_noise_sweep(&grid, probe, readout, true)?;
    assert_eq!(points.len(), grid.len());
    for (a, b) in expected.iter().zip(points) {
        assert_eq!(a.to_bits(), b.to_bits());
    }
    let bad = [grid[0], cfg.period.recip(), -1.];
    let serial = ScalarSweep::model_noise_sweep(&orbit, &bad, probe, readout, true).unwrap_err();
    let parallel = orbit
        .model_noise_sweep(&bad, probe, readout, true)
        .unwrap_err();
    assert_eq!(serial.to_string(), parallel.to_string());
    Ok(())
}

#[test]
#[ignore = "paired release timings"]
fn paired_release() -> Result<()> {
    let mut reference = Vec::new();
    for workers in [1, 4, 8] {
        let (bits, times) = run(workers, 256, 32)?;
        if workers == 1 {
            dump(&bits);
            reference.clone_from(&bits);
        } else {
            compare(&reference, &bits, workers);
        }
        println!(
            "{workers}T {:016x} ns mixer_pss pnoise pstb lc_pss floquet phase {:?} total {}",
            digest(&bits),
            times.map(|t| t.as_nanos()),
            times.iter().sum::<Duration>().as_nanos()
        );
    }
    Ok(())
}
