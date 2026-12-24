use std::f64::consts::TAU;
use zams_solve::*;
use Complex64 as Z;

const F: [f64; 2] = [1e6, 1.1e6];
const K5: QpLattice = QpLattice::Diamond { order: 5 };

fn sine(hz: f64, peak: f64) -> Result<Source> {
    Ok(Source::Analytic(AnalyticWaveform::parse(
        "sin",
        &[0., peak, hz],
        1e-9,
        1.,
    )?))
}

struct Shunt([Node; 1]);
impl DeviceEval for Shunt {
    fn nodes(&self) -> &[Node] {
        &self.0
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
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.f[0] = p.x[0].powi(3);
        s.jf[0] = 3. * p.x[0].powi(2);
        EvalFlags::default()
    }
}

// Norton equivalent of a two-tone Thevenin source. R=1, g1=0.25, g3=1.
fn feedback(peak: f64) -> Result<(Circuit, Node)> {
    let mut b = CircuitBuilder::new();
    let v = b.node("out");
    for hz in F {
        b.current(GROUND, v, sine(hz, peak)?);
    }
    b.resistor(v, GROUND, 1.);
    b.resistor(v, GROUND, 4.);
    b.device(Box::new(Shunt([v])));
    Ok((b.build()?, v))
}

fn db(x: f64) -> f64 {
    20. * x.log10()
}

#[test]
fn qp_feedback_cubic_iip3() -> Result<()> {
    let a1 = 1. / 1.25_f64;
    let available_dbm = |peak: f64| 10. * (1000. * peak.powi(2) / 8.).log10();
    let reference = available_dbm((4. / (3. * a1.powi(3))).sqrt());
    let peaks = [0.009, 0.018];
    let mut intercepts = [[0.; 2]; 2];
    for (i, peak) in peaks.into_iter().enumerate() {
        let (c, node) = feedback(peak)?;
        let cert = c.certify_qp_im3(F[0], F[1], K5, node)?;
        for (side, im3) in cert.im3()?.into_iter().enumerate() {
            intercepts[side][i] = available_dbm(peak) + 0.5 * db(peak * a1 / (2. * im3));
        }
    }
    for pair in intercepts {
        let iip3 = qp_zero_drive_iip3(peaks.map(available_dbm), pair)?;
        eprintln!("IIP3 error {:+.7} dB", iip3 - reference);
        assert!((iip3 - reference).abs() <= 0.01, "{iip3} vs {reference}");
    }
    Ok(())
}

#[test]
fn qp_commensurate_tran_parity() -> Result<()> {
    let (c, node) = feedback(0.018)?;
    let orbit = c.harmonic_balance_qp(F[0], F[1], K5)?;
    assert!(c
        .harmonic_balance_qp(2., 3., QpLattice::Diamond { order: 3 })
        .unwrap_err()
        .to_string()
        .contains("overlap"));
    let period = 1. / 1e5;
    let n = 2048;
    let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
    let mut bins = [Z::default(); 4];
    sim.advance(2. * period)?;
    for i in 1..=n {
        let phase = i as f64 / n as f64;
        sim.advance((2. + phase) * period)?;
        for (z, h) in bins.iter_mut().zip([10, 11, 9, 12]) {
            let (s, c) = (-TAU * h as f64 * phase).sin_cos();
            *z += Z::new(c, s) * (sim.voltage(node) / n as f64);
        }
    }
    for ((a, b), z) in [(1, 0), (0, 1), (2, -1), (-1, 2)].into_iter().zip(bins) {
        let diff = db(orbit.coefficient(a, b, node).unwrap().abs() / z.abs());
        eprintln!("({a},{b}) transient parity {diff:+.7} dB");
        assert!(diff.abs() <= 0.05, "({a},{b}) {diff} dB");
    }
    Ok(())
}

#[path = "../support/m40_direct.rs"]
mod direct;

#[test]
fn qp_kill_rule() -> Result<()> {
    direct::compare()
}

// A small, narrow conduction pocket near the coincident positive peaks.
// It is negligible on the AC row scale but dominates the IM3 bins.
struct Peak([Node; 1]);
impl DeviceEval for Peak {
    fn nodes(&self) -> &[Node] {
        &self.0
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
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let d = (p.x[0] - 1.99).max(0.);
        s.f[0] = 0.001 * d * d;
        s.jf[0] = 0.002 * d;
        EvalFlags::default()
    }
}

#[test]
fn qp_im3_slope_and_false_certificate() -> Result<()> {
    let mut previous: Option<(f64, [f64; 2])> = None;
    for peak in [0.002, 0.004, 0.008, 0.016] {
        let (c, v) = feedback(peak)?;
        let im3 = c.certify_qp_im3(F[0], F[1], K5, v)?.im3()?;
        if let Some((last, prior)) = previous {
            for (p, q) in im3.into_iter().zip(prior) {
                let slope = db(p / q) / db(peak / last);
                eprintln!("IM3 slope {slope:.7}");
                assert!((slope - 3.).abs() <= 0.02, "slope {slope}");
            }
        }
        previous = Some((peak, im3));
    }
    let mut b = CircuitBuilder::new();
    let v = b.node("peak");
    b.resistor(v, GROUND, 1.);
    for hz in F {
        b.current(GROUND, v, sine(hz, 1.)?);
    }
    b.device(Box::new(Peak([v])));
    let c = b.build()?;
    let orbit = c.harmonic_balance_qp(F[0], F[1], K5)?;
    assert!(orbit.truncation_defect <= 1e-6);
    let error = c.certify_qp_im3(F[0], F[1], K5, v).unwrap_err();
    eprintln!("defect {:.5e}, {error}", orbit.truncation_defect);
    assert_eq!(
        HbInputDiagnostic::from_error(&error),
        Some(HbInputDiagnostic::Im3Drift),
        "{error}"
    );
    Ok(())
}

#[test]
fn qpnoise_single_tone_limit() -> Result<()> {
    let mut white = 0.;
    for kf in [0., 1e-12] {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.current(GROUND, out, Source::Dc(30e-6));
        b.current(GROUND, out, sine(F[0], 1e-6)?);
        b.current(GROUND, out, sine(F[1], 0.)?);
        b.resistor(out, GROUND, 1000.);
        b.capacitor(out, GROUND, 10e-12);
        b.diode_model(
            out,
            GROUND,
            DiodeModel {
                isat: 1e-6,
                vt: 0.025,
                kf,
                ..Default::default()
            },
        )?;
        let c = b.build()?;
        let probes = [(out, GROUND); 2];
        let hb = c.harmonic_balance(F[0], 5)?;
        let cert = c.certify_qp(F[0], F[1], K5)?;
        // Half the first tone overlaps its conjugate. On this 10:11
        // torus it also translates to DC at (5,-5), so use it only
        // for white noise.
        let offsets = [1003., if kf == 0. { 0.5 * F[0] } else { 10007. }];
        let points = c.hb_qpnoise_sweep(&cert, &offsets, probes)?;
        for (&hz, point) in offsets.iter().zip(&points) {
            let single = c.hb_pnoise_devices(&hb, hz, probes)?;
            let diff = 10. * (point.output_psd[0][0].re / single.output_psd[0][0].re).log10();
            eprintln!("noise parity {hz} Hz KF={kf:e} {diff:+.7e} dB");
            assert!(diff.abs() <= 0.05, "{hz} Hz, KF={kf}, drift {diff} dB");
        }
        let power = points[0].output_psd[0][0].re;
        if kf == 0. {
            white = power;
        } else {
            assert!(power > white * 2.);
            let e = c
                .hb_qpnoise_devices(&cert, F[0].next_up(), probes)
                .unwrap_err();
            assert_eq!(
                HbInputDiagnostic::from_error(&e),
                Some(HbInputDiagnostic::NoiseSingularity),
                "{e}"
            );
        }
        let raw = c.harmonic_balance_qp(F[0], F[1], QpLattice::Diamond { order: 4 })?;
        assert!(cert.validate(&c, &raw).is_err());
        let mut edited = cert.orbit().clone();
        edited.harmonics[0][0].im = -0.;
        assert!(cert.validate(&c, &edited).is_err());
        let other = feedback(0.01)?.0;
        assert!(other.hb_qpnoise_devices(&cert, 1003., probes).is_err());
        assert!(cert.im3().is_err());
    }
    Ok(())
}

#[test]
fn qp_refinement_budget_and_noise_stability() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let v = b.node("in");
    for hz in F {
        b.current(GROUND, v, sine(hz, 0.005)?);
    }
    b.resistor(v, GROUND, 1.);
    b.device(Box::new(Shunt([v])));
    for i in 1..16 {
        let w = b.node(&format!("tap{i}"));
        b.resistor(w, v, 1.);
    }
    let c = b.build()?;
    c.certify_qp_im3(F[0], F[1], K5, v)?;

    // A genuinely two-axis linear orbit. The sidebands at ±f1/2
    // are both legitimate inputs to the white-noise covariance.
    for f2 in [F[1], F[0] * 2_f64.sqrt()] {
        let mut b = CircuitBuilder::new();
        let v = b.node("v");
        for hz in [F[0], f2] {
            b.current(GROUND, v, sine(hz, 1e-4)?);
        }
        b.resistor(v, GROUND, 100.);
        let c = b.build()?;
        let cert = c.certify_qp(F[0], f2, K5)?;
        let point = c.hb_qpnoise_devices(&cert, F[0] / 2., [(v, GROUND); 2]);
        if f2 == F[1] {
            let white = 4. * 1.380649e-23 * 300.15 * 100.;
            assert!((point?.output_psd[0][0].re / white - 1.).abs() < 1e-9);
        } else {
            let e = point.unwrap_err();
            assert_eq!(
                HbInputDiagnostic::from_error(&e),
                Some(HbInputDiagnostic::StabilityUndecidable),
                "{e}"
            );
        }
    }
    Ok(())
}

#[test]
fn qp_refuses_retained_bin_above_fit() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let v = b.node("in");
    for hz in F {
        b.current(GROUND, v, sine(hz, 0.005)?);
    }
    let fit = passive::PassiveModel::fit(1, &[0., 2e6], &[Z::new(0.1, 0.); 2], 0, None)?;
    b.passive_channel(&[v], 50., std::sync::Arc::new(fit))?;
    let c = b.build()?;
    let err = c.harmonic_balance_qp(F[0], F[1], K5).unwrap_err();
    assert_eq!(
        HbInputDiagnostic::from_error(&err),
        Some(HbInputDiagnostic::OutsideFitBand)
    );
    Ok(())
}

#[test]
fn qpnoise_checks_shifted_sidebands_at_each_offset() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let v = b.node("in");
    for hz in F {
        b.current(GROUND, v, sine(hz, 0.005)?);
    }
    b.resistor(v, GROUND, 50.);
    let fit = passive::PassiveModel::fit(1, &[0., 7.8e6], &[Z::new(0.1, 0.); 2], 0, None)?;
    b.passive_channel(&[v], 50., std::sync::Arc::new(fit))?;
    let c = b.build()?;
    let cert = c.certify_qp(F[0], F[1], K5)?;
    let probes = [(v, GROUND); 2];
    // The (0,5) sideband lands exactly on the fit edge at a 2.3 MHz offset.
    c.hb_qpnoise_devices(&cert, 2.3e6, probes)?;
    for offset in [2.3e6 + 1., 1e9] {
        let err = c
            .hb_qpnoise_sweep(&cert, &[1e3, offset], probes)
            .unwrap_err();
        assert_eq!(
            HbInputDiagnostic::from_error(&err),
            Some(HbInputDiagnostic::OutsideFitBand),
            "{err}"
        );
    }
    Ok(())
}

#[test]
fn qpnoise_mixed_flicker_bins_and_sweep_reuse() -> Result<()> {
    use std::sync::{
        atomic::{AtomicUsize, Ordering::Relaxed},
        Arc,
    };

    struct Modulated(Node, Arc<AtomicUsize>);
    impl DeviceEval for Modulated {
        fn nodes(&self) -> &[Node] {
            std::slice::from_ref(&self.0)
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn charge_conserving_terminals(&self) -> bool {
            false
        }
        fn evaluate(&self, _: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.clear(1);
            Default::default()
        }
        fn noise_capability(&self) -> NoiseCapability {
            NoiseCapability::Colored
        }
        fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
            Ok(vec![])
        }
        fn flicker_noise_sources(&self, bias: &[f64]) -> Result<Vec<(Node, Node, PowerLaw)>> {
            self.1.fetch_add(1, Relaxed);
            Ok(vec![(
                self.0,
                GROUND,
                PowerLaw {
                    pwr: 1e-10 * (1. + 0.25 * bias[0].powi(2)).powi(2),
                    exp: 1.,
                },
            )])
        }
    }

    let count = Arc::new(AtomicUsize::new(0));
    let mut b = CircuitBuilder::new();
    let v = b.node("out");
    for hz in F {
        b.current(GROUND, v, sine(hz, 1.)?);
    }
    b.resistor(v, GROUND, 1.);
    b.device(Box::new(Modulated(v, count.clone())));
    let c = b.build()?;
    let cert = c.certify_qp(F[0], F[1], K5)?;
    let probes = [(v, GROUND); 2];
    let offsets = [1003., 100003., 2100003.];
    count.store(0, Relaxed);
    c.hb_qpnoise_devices(&cert, offsets[0], probes)?;
    let samples = count.swap(0, Relaxed);
    let sweep = c.hb_qpnoise_sweep(&cert, &offsets, probes)?;
    assert!(samples > 0);
    assert_eq!(samples, count.load(Relaxed));
    // The square of sin(x)+sin(y) contains both sum and difference
    // frequencies. Probe just 3 Hz from each to isolate the mixed terms.
    for (point, hz) in sweep.iter().zip(offsets) {
        let pair = |f: f64| (hz - f).abs().recip() + (hz + f).recip();
        let [a, b] = F;
        let fold = 1.25_f64.powi(2) / hz
            + (pair(2. * a) + pair(2. * b)) / 256.
            + (pair(b - a) + pair(a + b)) / 64.;
        let expected = 1e-10 * fold + 4. * 1.380649e-23 * 300.15;
        let actual = point.output_psd[0][0].re;
        assert!(
            (actual / expected - 1.).abs() < 1e-9,
            "{hz} Hz {actual} vs {expected}"
        );
    }
    Ok(())
}
