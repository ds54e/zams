//! Build this target in release mode against 405dff43 and keep a copy of the
//! test executable outside the build tree. Set HB_BASELINE to that executable
//! and run the candidate with --ignored --nocapture for paired timings.
//! On the benchmark host use
//! `flock -x /tmp/zams-gate.lock flock -x /tmp/zams-host.lock taskset -c 0-3`
//! before the candidate test executable.
use std::{f64::consts::TAU, path::Path, process::Command, time::Instant};
use zams_solve::{
    AnalyticWaveform, AutoHb, AutoHbDiagnostic, CircuitBuilder, Complex64 as Z, DeviceEval,
    EvalFlags, EvalPoint, HarmonicBalance, HbInputDiagnostic, LocalStamp, Node, Result, Source,
    GROUND,
};

struct Limiter(Node);

impl DeviceEval for Limiter {
    fn nodes(&self) -> &[Node] {
        std::slice::from_ref(&self.0)
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let v = p.x[0];
        s.f[0] = 1e-3 * v * ((4. / 3.) * v * v - 1.);
        s.jf[0] = 1e-3 * (4. * v * v - 1.);
        EvalFlags::default()
    }
}

fn options(tank: Node) -> AutoHb {
    AutoHb {
        probe: (tank, GROUND),
        frequency_band_hz: (0.9e9 / TAU, 1.1e9 / TAU),
        harmonics: 7,
        initial_amplitude: 0.02,
    }
}

fn spectrum(words: &mut Vec<u64>, bands: &[Vec<Z>]) {
    for z in bands.iter().flatten() {
        assert!(z.is_finite());
        words.extend([z.re.to_bits(), z.im.to_bits()]);
    }
}

fn record(words: &mut Vec<u64>, hb: &HarmonicBalance, steps: usize) {
    words.extend([hb.frequency_hz.to_bits(), hb.fft_size as u64, steps as u64]);
    spectrum(words, &hb.harmonics);
}

// Cold circuits keep both the stability certificate and adjoint caches empty.
// Time just the public calls and compare every returned coefficient afterwards.
fn run(workers: usize, cross_check: bool) -> Result<([u128; 3], Vec<u64>)> {
    let mut words = Vec::new();
    let mut b = CircuitBuilder::new();
    let tank = b.node("tank");
    b.capacitor(tank, GROUND, 1e-9);
    b.inductor(tank, GROUND, 1e-9);
    b.device(Box::new(Limiter(tank)));
    let c = b.build()?;
    c.set_osdi_workers(workers);
    let start = Instant::now();
    let (hb, steps) = c.harmonic_balance_auto_counted(options(tank))?;
    let auto = start.elapsed().as_nanos();
    // Weakly nonlinear LC tank. The fundamental of (4/3)v³ cancels
    // the negative conductance at 1 V peak, with O(1/Q²) pulling.
    let v = hb.harmonics[1][tank.0];
    assert!(steps > 1 && (hb.frequency_hz * TAU / 1e9 - 1.).abs() <= 1e-6);
    assert!((2. * v.re - 1.).abs() <= 1e-6 && v.im == 0.);
    record(&mut words, &hb, steps);
    if cross_check {
        // A complete resonance scan and a first-active scan select the
        // same unique mode. Use the local math library for both.
        let scan = c.harmonic_balance_auto_mode(options(tank), 1e9 / TAU)?;
        let mut other = Vec::new();
        record(&mut other, &scan, steps);
        assert_eq!(other, words);
    }
    let start = Instant::now();
    let adj = c.hb_auto_adjoint(&hb)?;
    let floquet = start.elapsed().as_nanos();
    assert!(adj.mu.abs() <= 1e-9 && adj.normalization_error <= 1e-6);
    assert!((adj.transverse_radius - (-TAU * 1e-3).exp()).abs() <= 1e-6);
    spectrum(&mut words, &adj.harmonics);
    words.extend(
        [
            adj.mu,
            adj.normalization_error,
            adj.df_unc_hz,
            adj.transverse_radius,
            adj.transverse_margin,
        ]
        .map(f64::to_bits),
    );

    // Pumped diode followed by a much faster RC pole. Exercise the driven
    // and strict noise certificates, and both quadratures of a PAC sweep.
    let mut b = CircuitBuilder::new();
    let [input, out] = ["in", "out"].map(|s| b.node(s));
    let f0 = 1e6;
    let pump = AnalyticWaveform::parse("sin", &[0., 30e-6, f0], 1e-9, 1e-6)?;
    b.current(GROUND, input, Source::Analytic(pump));
    b.resistor(input, GROUND, 1e3);
    b.diode(input, GROUND, 1e-8, 0.025);
    b.capacitor(input, GROUND, 1e-10);
    b.resistor(input, out, 50.);
    b.capacitor(out, GROUND, 1e-12);
    let c = b.build()?;
    c.set_osdi_workers(workers);
    let rhs = [Z::new(1., 0.), Z::default()];
    let offsets = [1e4, 1e5, 0.49e6, 0.51e6];
    let start = Instant::now();
    let (hb, steps) = c.harmonic_balance_counted(f0, 15)?;
    let plan = c.hb_pac_plan(&hb)?;
    let responses = plan.sweep(&offsets, &rhs)?;
    let noise = c.hb_pnoise_devices(&hb, 1e5, [(out, GROUND), (input, GROUND)])?;
    let driven = start.elapsed().as_nanos();
    record(&mut words, &hb, steps);
    assert_eq!(responses.len(), offsets.len());
    if cross_check {
        // The two sideband grids coincide at exactly half the pump.
        assert!(plan.pac(0.5 * f0, &rhs).is_err());
    }
    for (response, hz) in responses.iter().zip(offsets) {
        let center = &response[15];
        let transfer = center[out.0] / center[input.0];
        assert!((transfer * Z::new(1., TAU * hz * 50e-12) - Z::new(1., 0.)).abs() <= 1e-6);
        let first = words.len();
        spectrum(&mut words, response);
        if cross_check {
            let mut scalar = Vec::new();
            spectrum(&mut scalar, &c.hb_pac(&hb, hz, &rhs)?);
            assert_eq!(scalar, &words[first..]);
        }
    }
    assert!(noise.output_psd[0][0].re > 0.);
    for z in [noise.output_psd, noise.half_band_psd]
        .into_iter()
        .flatten()
        .flatten()
    {
        assert!(z.is_finite());
        words.extend([z.re.to_bits(), z.im.to_bits()]);
    }
    Ok(([auto, floquet, driven], words))
}

// For C dv/dt + G v = i(t), the exact multiplier exp(-G/(C f0))
// crosses +1 at G = 0. Supply the periodic particular solution directly
// so the neutral case need not pass a singular DC solve.
fn feedback_sweep(workers: usize) -> Result<()> {
    let f0 = 1e6;
    for g in [1e-4, 0., -1e-4] {
        let mut b = CircuitBuilder::new();
        let v = b.node("rc");
        b.capacitor(v, GROUND, 1e-9);
        b.resistor(v, GROUND, 1e3);
        b.vccs(v, GROUND, v, GROUND, g - 1e-3);
        let pump = AnalyticWaveform::parse("sin", &[0., 1e-3, f0], 1e-9, 1e-6)?;
        b.current(GROUND, v, Source::Analytic(pump));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let tone = Z::new(0., -0.5e-3) / Z::new(g, TAU * f0 * 1e-9);
        let orbit = HarmonicBalance {
            frequency_hz: f0,
            harmonics: vec![vec![Z::default()], vec![tone]],
            fft_size: 16,
        };
        let result = c.hb_pac(&orbit, 1e5, &[Z::new(1., 0.)]);
        if g > 0. {
            let gain = result?[1][0];
            assert!((gain * Z::new(g, TAU * 1e5 * 1e-9) - Z::new(1., 0.)).abs() <= 1e-6);
        } else if g < 0. {
            let err = result.unwrap_err();
            assert!(err.to_string().contains("unstable orbit"), "{err}");
        } else {
            assert_eq!(
                HbInputDiagnostic::from_error(&result.unwrap_err()),
                Some(HbInputDiagnostic::StabilityUndecidable)
            );
        }
    }
    Ok(())
}

// Keep DC regular and inject a bad derivative only in the transient
// linearization. This must not be reported as a passive oscillator.
struct InvalidDerivative(Node, f64);

impl DeviceEval for InvalidDerivative {
    fn nodes(&self) -> &[Node] {
        std::slice::from_ref(&self.0)
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        if p.tran && p.x[0] > 0.5 {
            s.jf[0] = self.1;
        }
        EvalFlags::default()
    }
}

#[test]
fn hb_stability_and_autonomous_zero_ulp() -> Result<()> {
    let (_, reference) = run(1, true)?;
    for workers in [1, 4, 8] {
        assert_eq!(run(workers, false)?.1, reference, "{workers}T");
        feedback_sweep(workers)?;
    }
    let mut b = CircuitBuilder::new();
    let v = b.node("dc");
    b.resistor(v, GROUND, 1000.);
    b.current(GROUND, v, Source::Dc(1e-3));
    let c = b.build()?;
    let cfg = options(v);
    let err = c.harmonic_balance_auto(cfg).unwrap_err();
    assert_eq!(
        AutoHbDiagnostic::from_error(&err),
        Some(AutoHbDiagnostic::NoStart)
    );
    let mut passive = CircuitBuilder::new();
    let tank = passive.node("lossy");
    passive.resistor(tank, GROUND, 1e3);
    passive.inductor(tank, GROUND, 1e-9);
    passive.capacitor(tank, GROUND, 1e-9);
    let err = passive
        .build()?
        .harmonic_balance_auto(options(tank))
        .unwrap_err();
    assert_eq!(
        AutoHbDiagnostic::from_error(&err),
        Some(AutoHbDiagnostic::NoStart)
    );
    for hz in [0., -1., f64::NAN, f64::INFINITY, f64::MAX] {
        let err = c.harmonic_balance_auto_mode(cfg, hz).unwrap_err();
        assert_eq!(
            HbInputDiagnostic::from_error(&err),
            Some(HbInputDiagnostic::InvalidFrequency)
        );
        let err = c
            .harmonic_balance_auto(AutoHb {
                frequency_band_hz: (hz, 1e9),
                ..cfg
            })
            .unwrap_err();
        assert_eq!(
            HbInputDiagnostic::from_error(&err),
            Some(HbInputDiagnostic::InvalidFrequency)
        );
    }
    for bad in [f64::NAN, f64::INFINITY] {
        let mut b = CircuitBuilder::new();
        let v = b.node("invalid");
        b.resistor(v, GROUND, 1e3);
        b.current(GROUND, v, Source::Dc(1e-3));
        b.device(Box::new(InvalidDerivative(v, bad)));
        let err = b.build()?.harmonic_balance_auto(options(v)).unwrap_err();
        assert!(err.to_string().contains("non-finite HB Jacobian"), "{err}");

        // The DC stamp is now valid. Only the positive peaks of the
        // periodic orbit expose the derivative during Floquet sampling.
        let mut b = CircuitBuilder::new();
        let v = b.node("pumped");
        b.resistor(v, GROUND, 1e3);
        b.capacitor(v, GROUND, 1e-10);
        let pump = AnalyticWaveform::parse("sin", &[0., 1e-3, 1e6], 1e-9, 1e-6)?;
        b.current(GROUND, v, Source::Analytic(pump));
        b.device(Box::new(InvalidDerivative(v, bad)));
        let tone = Z::new(0., -0.5e-3) / Z::new(1e-3, TAU * 1e-4);
        let orbit = HarmonicBalance {
            frequency_hz: 1e6,
            harmonics: vec![vec![Z::default()], vec![tone]],
            fft_size: 16,
        };
        let err = b
            .build()?
            .hb_pac(&orbit, 1e5, &[Z::new(1., 0.)])
            .unwrap_err();
        assert_eq!(
            HbInputDiagnostic::from_error(&err),
            Some(HbInputDiagnostic::StabilityUndecidable)
        );
        assert!(err.to_string().contains("non-finite HB Jacobian"), "{err}");
    }
    Ok(())
}

const RUNS: usize = 5;

fn sample(binary: &Path, workers: usize) -> ([u128; 3], String) {
    let output = Command::new(binary)
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "--nocapture",
        ])
        .env("HB_BENCH_WORKERS", workers.to_string())
        .output()
        .unwrap();
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(
        output.status.success(),
        "{stdout} {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let line = stdout
        .split_once("HB_SAMPLE ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap();
    let mut fields = line.splitn(4, ' ');
    let times = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    (times, fields.next().unwrap().to_owned())
}

#[test]
#[ignore = "paired release benchmark"]
fn paired_release_benchmark() -> Result<()> {
    if let Ok(workers) = std::env::var("HB_BENCH_WORKERS") {
        let workers = workers.parse().unwrap();
        let (_, words) = run(workers, false)?;
        let mut totals = [0; 3];
        for _ in 0..RUNS {
            let (times, current) = run(workers, false)?;
            assert_eq!(current, words);
            for (sum, ns) in totals.iter_mut().zip(times) {
                *sum += ns;
            }
        }
        let [a, b, c] = totals;
        println!("HB_SAMPLE {a} {b} {c} {words:x?}");
        return Ok(());
    }
    let candidate = std::env::current_exe().unwrap();
    let baseline =
        std::env::var_os("HB_BASELINE").expect("set HB_BASELINE to the release test executable");
    let mut reference = None;
    for workers in [1, 4, 8] {
        let mut pairs = Vec::new();
        for i in 0..7 {
            let mut bins = [Path::new(&baseline), &candidate];
            if i % 2 == 1 {
                bins.reverse();
            }
            let mut samples = bins.map(|bin| sample(bin, workers));
            if i % 2 == 1 {
                samples.reverse();
            }
            let [(old, a), (new, b)] = samples;
            assert_eq!(a, b, "{workers}T baseline vs candidate");
            assert_eq!(reference.get_or_insert(a), &b, "{workers}T vs 1T");
            pairs.push((old, new));
        }
        for (i, label) in ["auto", "Floquet", "driven", "total"].iter().enumerate() {
            let time = |t: &[u128; 3]| if i == 3 { t.iter().sum() } else { t[i] };
            let ratio = |(a, b): &([u128; 3], [u128; 3])| time(a) as f64 / time(b) as f64;
            pairs.sort_by(|x, y| ratio(x).total_cmp(&ratio(y)));
            let median = &pairs[pairs.len() / 2];
            println!(
                "{label} {workers}T {RUNS} runs, median of 7 pairs: {} ns -> {} ns ({:.4}x)",
                time(&median.0),
                time(&median.1),
                ratio(median)
            );
        }
    }
    Ok(())
}
