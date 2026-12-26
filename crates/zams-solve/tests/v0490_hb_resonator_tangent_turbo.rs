//! Build this target in release mode first on 405dff43 and save the test
//! executable as HB_BASELINE. With that path exported on the same host run
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release \
//!   -p zams-solve --test v0490_hb_resonator_tangent_turbo -- --ignored --nocapture

use std::{f64::consts::TAU, path::Path, process::Command, time::Instant};
use zams_solve::{
    AnalyticWaveform, AutoHb, Circuit, CircuitBuilder, Complex64 as Z, DeviceEval, EvalFlags,
    EvalPoint, HarmonicBalance, HbMismatchParameter, LocalStamp, Node, Result, Source, GROUND,
};

const F: f64 = 10e6;
const W: f64 = TAU * F;
const CM: f64 = 20e-15;
const C0: f64 = 2e-12;
const LM: f64 = 1. / (W * W * CM);
const RM: f64 = W * LM / 1e6;

// A cubic shunt sustains the crystal. With a distinct output terminal,
// the same law is a feed-forward mixer with known conversion products.
struct Cubic {
    nodes: Vec<Node>,
    linear: f64,
    cubic: f64,
    charge: bool,
}

impl DeviceEval for Cubic {
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        self.charge
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let v = p.x[0];
        let n = self.nodes.len();
        s.f[n - 1] = self.linear * v + self.cubic * v * v * v;
        s.jf[(n - 1) * n] = self.linear + 3. * self.cubic * v * v;
        EvalFlags::default()
    }
}

struct Crystal {
    full: Circuit,
    open: Circuit,
    options: AutoHb,
    pins: [[Node; 2]; 3],
}

fn crystal(workers: usize, gain: f64, rm: f64, lm: f64, charge: bool) -> Result<Crystal> {
    let build = |arm: bool| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let x = b.node("x");
        b.capacitor(x, GROUND, C0);
        let reactance = 1. / (W * (1. + CM / C0).sqrt() * C0);
        let loss = RM / (RM * RM + reactance * reactance);
        b.device(Box::new(Cubic {
            nodes: vec![x],
            linear: -gain * loss,
            cubic: 8. * loss / 3.,
            charge,
        }));
        let mut pins = [[GROUND; 2]; 3];
        if arm {
            let i = b.node("i");
            let j = b.node("j");
            b.inductor(x, i, lm);
            b.resistor(i, j, rm);
            b.capacitor(j, GROUND, CM);
            pins = [[x, i], [i, j], [j, GROUND]];
        }
        let c = b.build()?;
        c.set_osdi_workers(workers);
        Ok((c, pins))
    };
    let (full, pins) = build(true)?;
    let options = AutoHb {
        probe: (pins[0][0], GROUND),
        frequency_band_hz: (0.9 * F, 1.1 * F),
        harmonics: 7,
        initial_amplitude: 1e-3,
    };
    Ok(Crystal {
        full,
        open: build(false)?.0,
        options,
        pins,
    })
}

fn words(out: &mut Vec<u64>, bands: &[Vec<Z>]) {
    for z in bands.iter().flatten() {
        assert!(z.is_finite());
        out.extend([z.re.to_bits(), z.im.to_bits()]);
    }
}

fn resonator(c: &Crystal, report: bool, out: &mut Vec<u64>) -> Result<u128> {
    let start = Instant::now();
    let point = c
        .full
        .harmonic_balance_resonator(&c.open, c.options, c.pins, report)?;
    let ns = start.elapsed().as_nanos();
    let orbit = point.orbit;
    let v = orbit.harmonics[1][c.pins[0][0].0];
    // High-Q parallel resonance. Finite ESR shifts this by O(1/Q²).
    assert!((orbit.frequency_hz / (F * (1. + CM / C0).sqrt()) - 1.).abs() < 1e-9);
    assert!(v.re > 0. && v.im == 0.);
    words(out, &orbit.harmonics);
    out.extend([orbit.frequency_hz.to_bits(), orbit.fft_size as u64]);
    assert_eq!(report, point.report.is_some());
    if let Some(r) = point.report {
        let w = TAU * orbit.frequency_hz;
        let z = RM.hypot(w * LM - 1. / (w * CM));
        assert!((2. * v.re / (z * r.arm_current_a) - 1.).abs() < 1e-9);
        assert!(r.neg_r_start_ohm < -RM && r.defect_ohm < 1e-9 * z);
        assert!(0. < r.t_start_s && r.t_start_s < r.t_90_s && !r.coupled);
        assert!(r.one_minus_mu2 > 0. && (r.mu2_abs + r.one_minus_mu2 - 1.).abs() < 1e-9);
        out.push(r.coupled as u64);
        let values = [
            r.detuning_ppm,
            r.arm_current_a,
            r.neg_r_start_ohm,
            r.neg_r_ohm,
            r.esr_ohm,
            r.pull_ppm_per_pf,
            r.seed_a,
            r.t_start_s,
            r.t_90_s,
            r.mu2_abs,
            r.one_minus_mu2,
            r.defect_ohm,
        ];
        assert!(values.iter().all(|v| v.is_finite()));
        out.extend(values.map(f64::to_bits));
    }
    Ok(ns)
}

const Z0: f64 = 50.;
const PEAK: f64 = 0.01;
const B: f64 = 0.004;

fn mixer(workers: usize) -> Result<(Circuit, HarmonicBalance, Node)> {
    let mut b = CircuitBuilder::new();
    let [x, y] = ["pump", "out"].map(|name| b.node(name));
    b.rf_port(x, GROUND, Z0, 0.)?;
    b.rf_port(y, GROUND, Z0, 0.)?;
    let tone = AnalyticWaveform::parse("sin", &[0., PEAK, F], 1e-10, 1. / F)?;
    b.named_current("pump", GROUND, x, Source::Analytic(tone), Z::default())?;
    b.device(Box::new(Cubic {
        nodes: vec![x, y],
        linear: 0.,
        cubic: B,
        charge: false,
    }));
    let c = b.build()?;
    c.set_osdi_workers(workers);
    let orbit = c.harmonic_balance(F, 7)?;
    Ok((c, orbit, y))
}

fn tangent(workers: usize, out: &mut Vec<u64>) -> Result<u128> {
    let (c, orbit, y) = mixer(workers)?;
    let a = Z::new(0., -0.5 * PEAK * Z0);
    let axes = [HbMismatchParameter::Primitive("pump.amplitude".into())];
    let start = Instant::now();
    let hot = c.hb_hot_ports(&orbit, 1, a)?;
    let adj = c.hb_mismatch(&orbit, &[1, 3, 1], (y, GROUND), &axes, &[[(0, 1.)]], None)?;
    let ns = start.elapsed().as_nanos();
    // d(Bv^3)/dv has DC and second harmonic coefficients 6B|a|^2 and 3Ba^2.
    let mix = a * a * (-6. * Z0 * B);
    assert!((hot[0].s[1][0] - Z::new(-12. * Z0 * B * a.abs().powi(2), 0.)).abs() < 1e-9);
    assert!((hot[0].t[1][0] - mix).abs() < 1e-9);
    assert!((hot[2].s[1][0] - mix).abs() < 1e-9);
    words(out, &orbit.harmonics);
    for p in hot {
        for matrix in [p.s, p.t, p.s0, p.t0] {
            words(out, &matrix);
        }
    }
    for p in adj.points {
        assert!((p.derivatives[0] - p.output * (3. / PEAK)).abs() < 1e-9);
        out.extend([p.derivatives[0].re.to_bits(), p.derivatives[0].im.to_bits()]);
    }
    Ok(ns)
}

// Keep construction and word comparisons outside every timed region.
fn measure(workers: usize) -> Result<([u128; 3], Vec<u64>)> {
    let mut bits = Vec::new();
    let scan = resonator(&crystal(workers, 3., RM, LM, false)?, false, &mut bits)?;
    let mut report = Vec::new();
    let startup = resonator(&crystal(workers, 3., RM, LM, false)?, true, &mut report)?;
    assert!(report.starts_with(&bits));
    let ports = tangent(workers, &mut report)?;
    Ok(([scan, startup, ports], report))
}

fn edge_cases() -> Result<()> {
    for (gain, rm, lm, reason) in [
        (0.8, RM, LM, "must exceed one"),
        (-1., RM, LM, "must exceed one"),
        (3., 3. * W * LM, LM, "overdamped"),
        // Positive finite components, but sqrt(L/C) / R underflows to zero.
        (3., 1e220, 1e-250, "overdamped"),
    ] {
        let c = crystal(1, gain, rm, lm, false)?;
        let err = c
            .full
            .harmonic_balance_resonator(&c.open, c.options, c.pins, false)
            .err()
            .expect("non-oscillating probe");
        assert!(err.to_string().contains(reason), "{err}");
    }
    let mut c = crystal(1, 3., RM, LM, false)?;
    let (mixer, mut orbit, _) = mixer(1)?;
    let one = Z::new(1., 0.);
    for invalid in [0., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        c.options.frequency_band_hz.1 = invalid;
        assert!(c
            .full
            .harmonic_balance_resonator(&c.open, c.options, c.pins, false)
            .is_err());
        orbit.frequency_hz = invalid;
        assert!(mixer.hb_hot_ports(&orbit, 1, one).is_err());
    }
    // Cancel a registered port's conductance at every frequency. Even
    // an unforced block has to pass the tangent factorization.
    let mut b = CircuitBuilder::new();
    let [x, y] = ["x", "y"].map(|s| b.node(s));
    b.rf_port(x, GROUND, Z0, 0.)?;
    b.resistor(y, GROUND, Z0);
    b.vccs(x, GROUND, x, GROUND, -1. / Z0);
    b.current(
        GROUND,
        y,
        Source::Analytic(AnalyticWaveform::parse(
            "sin",
            &[0., PEAK, F],
            1e-10,
            1. / F,
        )?),
    );
    orbit.frequency_hz = F;
    let err = b.build()?.hb_hot_ports(&orbit, 1, one).unwrap_err();
    assert!(err.to_string().contains("singular"), "{err}");
    Ok(())
}

#[test]
fn crystal_and_mixer_zero_ulp() -> Result<()> {
    let (_, reference) = measure(1)?;
    // Declare a zero charge law to exercise the general phase sampler
    // on exactly the same crystal, even when no release binary is present.
    let mut general = Vec::new();
    resonator(&crystal(1, 3., RM, LM, true)?, false, &mut general)?;
    assert!(reference.starts_with(&general));
    for workers in [4, 8] {
        let (_, bits) = measure(workers)?;
        assert_eq!(reference, bits, "{workers}T");
    }
    edge_cases()
}

fn run(binary: &Path, workers: usize) -> ([u128; 3], String) {
    let result = Command::new(binary)
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "--nocapture",
        ])
        .env("HB_TURBO_SAMPLE", workers.to_string())
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let output = String::from_utf8(result.stdout).unwrap();
    let line = output
        .split_once("HB_SAMPLE ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap();
    let (times, words) = line.split_once('|').unwrap();
    let mut times = times.split_whitespace();
    (
        std::array::from_fn(|_| times.next().unwrap().parse().unwrap()),
        words.to_owned(),
    )
}

#[test]
#[ignore = "paired release benchmark with HB_BASELINE on the same host"]
fn paired_release_benchmark() -> Result<()> {
    if let Ok(workers) = std::env::var("HB_TURBO_SAMPLE") {
        let ([scan, report, tangent], bits) = measure(workers.parse().unwrap())?;
        println!("HB_SAMPLE {scan} {report} {tangent}|{bits:x?}");
        return Ok(());
    }
    let base = std::env::var_os("HB_BASELINE")
        .expect("set HB_BASELINE to the 405dff43 release test executable");
    let new = std::env::current_exe().unwrap();
    let mut expected = None;
    for workers in [1, 4, 8] {
        let mut pairs = [Vec::new(), Vec::new(), Vec::new()];
        for i in 0..5 {
            let (before, after) = if i % 2 == 0 {
                (run(Path::new(&base), workers), run(&new, workers))
            } else {
                let after = run(&new, workers);
                (run(Path::new(&base), workers), after)
            };
            // Compare complete words across builds, repetitions and worker counts.
            assert_eq!(before.1, after.1);
            assert_eq!(expected.get_or_insert(before.1), &after.1);
            for (j, samples) in pairs.iter_mut().enumerate() {
                let (a, b) = (before.0[j] as f64, after.0[j] as f64);
                samples.push((a / b, a / 1e6, b / 1e6));
            }
        }
        for (case, mut samples) in ["resonator scan", "resonator with startup", "tangent"]
            .into_iter()
            .zip(pairs)
        {
            samples.sort_by(|a, b| a.0.total_cmp(&b.0));
            let (ratio, a, b) = samples[samples.len() / 2];
            println!("{case} {workers}T median of 5 pairs, baseline {a:.6} ms, optimized {b:.6} ms, {ratio:.3}×");
        }
    }
    Ok(())
}
