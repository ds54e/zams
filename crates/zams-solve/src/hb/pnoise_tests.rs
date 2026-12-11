use super::*;
use crate::{
    floquet::{ForcedOrbit, NoiseReadout, NoiseSpectrum, Shooting},
    osdi_dir, parse_spice_str, AnalyticWaveform, CircuitBuilder, Config, DeviceEval, EvalFlags,
    EvalPoint, LocalStamp, Method, Simulator, Source,
};
use std::f64::consts::{PI, TAU};

const F0: f64 = 16_777_216.;
const T: f64 = 1. / F0;
const KB: f64 = 1.380649e-23;
const TEMP: f64 = 300.15;

fn tone(dc: f64, peak: f64, degrees: f64) -> Result<Source> {
    Ok(Source::Analytic(AnalyticWaveform::parse(
        "sin",
        &[dc, peak, F0, 0., 0., degrees],
        T / 1024.,
        T,
    )?))
}

fn close(actual: f64, expected: f64, rel: f64) {
    assert!(
        (actual / expected - 1.).abs() <= rel,
        "{actual:e} vs {expected:e}"
    );
}

#[test]
fn rc_thermal_noise() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let r = 1e3;
    let cap = 2e-11;
    b.resistor(out, GROUND, r);
    b.capacitor(out, GROUND, cap);
    b.current(GROUND, out, tone(0., 1e-3, 0.)?);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 4)?;
    for hz in [0., 0.2 * F0, F0, 2.5 * F0, 17. * F0] {
        let pt = c.hb_pnoise(&orbit, hz, out, |_, _| {
            Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(4. * KB * TEMP / r),
            )])
        })?;
        let reference = 4. * KB * TEMP * r / (1. + (TAU * hz * r * cap).powi(2));
        close(pt.output_psd, reference, 1e-7);
        assert_eq!(pt.output_psd.to_bits(), pt.half_band_psd.to_bits());
    }
    Ok(())
}

#[test]
fn eight_k_product_does_not_alias_to_dc() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.current(GROUND, out, tone(0., 1., 0.)?);
    let c = b.build()?;
    for k in [4, 16] {
        let orbit = c.harmonic_balance(F0, k)?;
        let mut samples = 0;
        let pt = c.hb_pnoise(&orbit, F0 / 3., out, |t, _| {
            samples += 1;
            let angle = 2. * k as f64 * TAU * F0 * t;
            Ok(vec![NoiseSource {
                rows: vec![(out, angle.cos())],
                spectrum: NoiseSpectrum::White(1. + (2. * angle).cos()),
            }])
        })?;
        assert!(samples >= 8 * k + 2);
        // (1+cos(2x)) cos²(x) has mean 3/4 and a nonzero 8K harmonic.
        close(pt.output_psd, 0.75, 1e-12);
        close(pt.half_band_psd, 0.75, 1e-12);
    }
    Ok(())
}

#[test]
fn voltage_driven_diode_branch_shot_noise_matches_bessel_i0() -> Result<()> {
    // The voltage source clamps the junction, so its branch current sees all
    // the diode shot noise. E[exp(x cos θ)] = I_0(x).
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    let vt = 0.03;
    let isat = 1e-11;
    let branch = b.voltage(d, GROUND, tone(5. * vt, 2. * vt, 32.)?);
    b.diode(d, GROUND, isat, vt);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 16)?;
    let point = c.hb_pnoise(&orbit, F0 / 4., branch, |_, x| {
        Ok(c.diode_white_noise(0, x)
            .map(|(p, n, psd)| NoiseSource::between(p, n, NoiseSpectrum::White(psd)))
            .collect())
    })?;
    let i0_at_two = 2.279_585_302_336_067;
    let expected = 2. * 1.602176634e-19 * isat * (5_f64.exp() * i0_at_two - 1.);
    close(point.output_psd, expected, 1e-6);
    Ok(())
}

// A noiseless unilateral mixer. At unit output conductance a current at
// the unit-terminated input has instantaneous gain 1 + B*cos(ωt + phase).
const B: f64 = 0.6;
struct Mixer([Node; 3]);
impl DeviceEval for Mixer {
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
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let gain = 1. + B * p.x[0];
        s.f[2] = -gain * p.x[1];
        s.jf[6] = -B * p.x[1];
        s.jf[7] = -gain;
        EvalFlags::default()
    }
}

#[test]
fn phase_sensitive_correlation_and_inner_band_diagnostic() -> Result<()> {
    let a = 0.8;
    let s0 = 1e-18;
    let mut b = CircuitBuilder::new();
    let [pump, input, out] = ["pump", "in", "out"].map(|s| b.node(s));
    // Shift the common origin so reversing the adjoint FFT sign breaks the test.
    let angle = 0.73_f64;
    b.voltage(pump, GROUND, tone(0., 1., 90. + angle.to_degrees())?);
    b.resistor(input, GROUND, 1.);
    b.resistor(out, GROUND, 1.);
    b.device(Box::new(Mixer([pump, input, out])));
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 1)?;
    for phi in [0., PI] {
        let mut points = Vec::new();
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            let mut phases = 0;
            let pt = c.hb_pnoise(&orbit, 0.3 * F0, out, |t, x| {
                let phase = TAU * F0 * t + angle;
                assert!((x[pump.0] - phase.cos()).abs() < 1e-14);
                let (i, n) = if phases < 32 {
                    (phases, 32)
                } else {
                    (phases - 32, 33)
                };
                assert_eq!(t, i as f64 / n as f64 * T);
                phases += 1;
                Ok(vec![NoiseSource::between(
                    input,
                    GROUND,
                    NoiseSpectrum::White(s0 * (1. + a * (phase + phi).cos())),
                )])
            })?;
            assert_eq!(phases, 65);
            close(
                pt.output_psd,
                s0 * (1. + B * B / 2. + a * B * phi.cos()),
                1e-12,
            );
            close(pt.half_band_psd, s0, 1e-12);
            points.push([pt.output_psd.to_bits(), pt.half_band_psd.to_bits()]);
        }
        assert_eq!(points[0], points[1]);
    }
    // Inject one source coherently into the input and output. The constant
    // gain cancels, leaving only the two mixing bands.
    let coherent = c.hb_pnoise(&orbit, F0 / 3., out, |_, _| {
        Ok(vec![NoiseSource::between(
            input,
            out,
            NoiseSpectrum::White(s0),
        )])
    })?;
    close(coherent.output_psd, s0 * B * B / 2., 1e-12);
    assert!(coherent.half_band_psd < 1e-28 * s0);
    Ok(())
}

#[test]
fn rejects_invalid_and_colored_sources_even_at_zero_gain() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.voltage(out, GROUND, tone(1., 0.1, 0.)?);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 4)?;
    let check = |spectrum, node, weight| {
        // The colored law or invalid injection first appears away from t=0.
        let mut s = Some(NoiseSource {
            rows: vec![(node, weight)],
            spectrum,
        });
        c.hb_pnoise(&orbit, F0 / 3., out, |t, _| {
            Ok(if t > T / 4. {
                s.take().into_iter().collect()
            } else {
                vec![]
            })
        })
        .unwrap_err()
        .to_string()
    };
    assert!(check(NoiseSpectrum::Flicker, GROUND, 0.).contains("1/f"));
    for psd in [-1., f64::INFINITY, f64::NAN] {
        assert!(check(NoiseSpectrum::White(psd), out, 1.).contains("density"));
    }
    for (n, w) in [(Node(999), 1.), (GROUND, f64::NAN)] {
        assert!(check(NoiseSpectrum::White(0.), n, w).contains("injection"));
    }
    Ok(())
}

#[test]
fn sg13g2_psp103_mixer_vs_shooting_time_average(
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("PSP103 PNoise test skipped because the model bundle is unavailable");
        return Ok(());
    }
    let deck_text =
        include_str!("../../tests/support/hb-pxf/psp103.sp").replace("16meg", &F0.to_string());
    let mut deck = parse_spice_str(&deck_text, Some(&root))?;
    deck.libraries.push(root.join("osdi/psp103.osdi"));
    let stock = unsafe { deck.build_circuit()? };
    let out = stock.node("out").unwrap();
    let hz = 1.25 * F0;
    let orbit = stock.harmonic_balance(F0, 31)?;
    let err = stock
        .hb_pnoise(&orbit, hz, out, |_, _| Ok(vec![]))
        .unwrap_err();
    assert!(err.to_string().contains("1/f"), "{err}");

    // Disable only the number/mobility fluctuation noise on the TT card.
    for (key, v) in &mut deck.models.get_mut("sg13g2_lv_nmos_psp").unwrap().numeric {
        if matches!(
            key.as_str(),
            "nfalw" | "nfblw" | "nfclw" | "nfaedgelw" | "nfbedgelw" | "nfcedgelw"
        ) {
            *v = 0.;
        }
    }
    let c = unsafe { deck.build_circuit()? };
    let out = c.node("out").unwrap();
    let dt = T / 512.;
    let sim = Simulator::new(
        c,
        Config {
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: dt,
            max_step: dt,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let c = &sim.circuit;
    let noise = |t: f64, x: &[f64]| {
        let mut sources = Vec::new();
        c.visit_native_white_noise(t, x, "PSP103 oracle", |source| {
            sources.push(NoiseSource {
                rows: source
                    .rows
                    .into_iter()
                    .map(|(n, w)| (Node(n as usize), w))
                    .collect(),
                spectrum: NoiseSpectrum::White(source.density),
            });
        })?;
        assert!(sources
            .iter()
            .any(|s| matches!(s.spectrum, NoiseSpectrum::White(v) if v > 0.)));
        sources.push(NoiseSource::between(
            out,
            c.node("rail").unwrap(),
            NoiseSpectrum::White(4. * KB * TEMP / 3000.),
        ));
        Ok(sources)
    };
    let solve = |workers| {
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance(F0, 31)?;
        c.hb_pnoise(&hb, hz, out, noise)
    };
    let one = solve(1)?;
    let twenty = solve(20)?;
    assert_eq!(one.output_psd.to_bits(), twenty.output_psd.to_bits());
    assert_eq!(one.half_band_psd.to_bits(), twenty.half_band_psd.to_bits());
    c.set_osdi_workers(1);
    let reference = ForcedOrbit::shoot(
        &sim,
        Shooting {
            period: T,
            max_newton: 8,
            atol: 1e-12,
            rtol: 1e-10,
        },
    )?
    .pnoise(hz, out, NoiseReadout::TimeAverage, noise)?;
    let db = 10. * (one.output_psd / reference).log10();
    eprintln!(
        "SG13G2 PSP103 output PSD: HB {:e}, shooting {reference:e}, Δ {db:.6} dB",
        one.output_psd
    );
    assert!(db.abs() <= 0.1);
    Ok(())
}

#[test]
fn matched_nport_and_rlgc_fold_signed_bosma_covariance() -> Result<()> {
    use crate::passive::{PassiveModel, RlgcLine};
    use std::sync::Arc;

    let z0 = 50.;
    let phases = [0., PI / 2.];
    let nport =
        PassiveModel::from_modes(vec![T / 24., T / 3.], vec![0.35, 0.2, 0.45, -0.1], vec![])?;
    let line = RlgcLine::single(0.4, 12., 250e-9, 0.003, 105e-12);
    let rlgc = PassiveModel::from_rlgc_frequency(&line, z0, None)?;
    for model in [nport, rlgc] {
        let model = Arc::new(model);
        let mut b = CircuitBuilder::new();
        let [v1, v2, out] = ["v1", "v2", "out"].map(|s| b.node(s));
        b.resistor(out, GROUND, 1.);
        for (name, port, phase) in [("lo1", v1, phases[0]), ("lo2", v2, phases[1])] {
            let lo = b.node(name);
            b.voltage(lo, GROUND, tone(0., 1., 90. + phase.to_degrees())?);
            b.resistor(port, GROUND, z0);
            b.device(Box::new(Mixer([lo, port, out])));
        }
        b.passive_nport(&[(v1, GROUND, z0), (v2, GROUND, z0)], model.clone())?;
        let c = b.build()?;
        let orbit = c.harmonic_balance(F0, 1)?;
        let hz = 0.25 * F0;
        let pt = c.hb_pnoise(&orbit, hz, out, |_, _| Ok(vec![]))?;

        // With matched loads the channel incident waves vanish. The two
        // voltages are sqrt(Z0) times the emitted waves. Contract the full
        // covariance directly as kT Z0 (||H||² - ||H S||²), independent of
        // both the solver adjoint and the Bosma square root.
        let mut expected = 0.;
        for h in [-1, 0, 1] {
            let fh = hz + f64::from(h) * F0;
            let mut s = model.frequency_scattering(fh.abs())?;
            if fh < 0. {
                for v in &mut s {
                    *v = v.conj();
                }
            }
            let gains = phases.map(|phase| {
                if h == 0 {
                    Z::new(1., 0.)
                } else {
                    super::super::phase(-f64::from(h) * phase) * (B / 2.)
                }
            });
            let loss = gains[0].norm2() + gains[1].norm2()
                - (gains[0] * s[0] + gains[1] * s[2]).norm2()
                - (gains[0] * s[1] + gains[1] * s[3]).norm2();
            let contribution = KB * TEMP * z0 * loss;
            if h == 0 {
                close(pt.half_band_psd, contribution, 1e-10);
            }
            expected += contribution;
        }
        close(pt.output_psd, expected, 1e-10);
    }
    Ok(())
}

#[test]
fn rejects_aliased_white_density_on_a_cosine_pump() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let pump = b.node("pump");
    let out = b.node("out");
    b.voltage(pump, GROUND, tone(0., 1., 90.)?);
    b.resistor(out, GROUND, 1.);
    let c = b.build()?;
    let coarse = c.harmonic_balance(F0, 1)?;
    let resolved = c.harmonic_balance(F0, 16)?;
    for doublings in [5, 6] {
        let sources = |_: f64, x: &[f64]| {
            let modulation = (0..doublings).fold(x[pump.0], |t, _| 2. * t * t - 1.);
            Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(1e-18 * (1. + 0.9 * modulation)),
            )])
        };
        let error = c.hb_pnoise(&coarse, F0 / 3., out, sources).unwrap_err();
        assert!(
            error.to_string().contains("unresolved HB PNoise"),
            "{error}"
        );
        let point = c.hb_pnoise(&resolved, F0 / 3., out, sources)?;
        close(point.output_psd, 1e-18, 1e-12);
        close(point.half_band_psd, 1e-18, 1e-12);
    }
    Ok(())
}

#[test]
fn unstable_negative_conductance_has_no_stationary_psd() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, 1.);
    // B1 out 0 I=-2*v(out). The homogeneous equation is dv/dt = v.
    b.vccs(out, GROUND, out, GROUND, -2.);
    b.current(
        GROUND,
        out,
        Source::Analytic(AnalyticWaveform::parse(
            "sin",
            &[0., 1., 1.],
            1. / 1024.,
            1.,
        )?),
    );
    let c = b.build()?;
    let orbit = c.harmonic_balance(1., 1)?;
    let err = c
        .hb_pnoise(&orbit, 0.1, out, |_, _| {
            panic!("unstable orbit reached noise integration")
        })
        .unwrap_err();
    assert!(err.to_string().contains("stable orbit"), "{err}");
    Ok(())
}

#[test]
fn flicker_descriptor_with_zero_sampled_power_rejected_before_integration() -> Result<()> {
    struct NarrowFlicker([Node; 1]);
    impl DeviceEval for NarrowFlicker {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn evaluate(&self, _: &EvalPoint<'_>, _: &mut LocalStamp) -> EvalFlags {
            EvalFlags::default()
        }
        fn declares_flicker_noise(&self) -> bool {
            true
        }
        fn flicker_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, crate::PowerLaw)>> {
            panic!("evaluated power despite a static declaration")
        }
    }
    let mut b = CircuitBuilder::new();
    let p = b.node("pump");
    b.voltage(p, GROUND, tone(0., 1., 90.)?);
    b.device(Box::new(NarrowFlicker([p])));
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 1)?;
    let err = c
        .hb_pnoise(&orbit, F0 / 3., p, |_, _| panic!("evaluated white noise"))
        .unwrap_err();
    assert!(err.to_string().contains("declared 1/f"), "{err}");
    Ok(())
}

#[test]
fn unresolved_lossless_oscillation_has_no_stationary_psd() -> Result<()> {
    // Backward Euler alone numerically damps these unit-modulus multipliers.
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.capacitor(out, GROUND, 1.);
    b.inductor(out, GROUND, 1. / (5.25 * TAU).powi(2));
    b.current(
        GROUND,
        out,
        Source::Analytic(AnalyticWaveform::parse(
            "sin",
            &[0., 1., 1.],
            1. / 1024.,
            1.,
        )?),
    );
    let c = b.build()?;
    let orbit = c.harmonic_balance(1., 1)?;
    let err = c
        .hb_pnoise(&orbit, 0.1, out, |_, _| Ok(vec![]))
        .unwrap_err();
    assert!(err.to_string().contains("Floquet"), "{err}");
    Ok(())
}

#[test]
fn cascade_of_matched_lines_has_stationary_thermal_noise() -> Result<()> {
    use crate::{
        passive::{PassiveModel, RlgcLine},
        Tline,
    };
    let mut b = CircuitBuilder::new();
    let [input, mid, out] = ["in", "mid", "out"].map(|name| b.node(name));
    let z0 = 50.;
    let line = RlgcLine::single(1., 10., 250e-9, 0.004, 100e-12);
    let model = PassiveModel::from_rlgc_frequency(&line, z0, None)?;
    b.passive_nport(&[(input, GROUND, z0), (mid, GROUND, z0)], model.into())?;
    b.tline(Tline {
        p1: mid,
        n1: GROUND,
        p2: out,
        n2: GROUND,
        z0,
        td: 1e-9,
    })?;
    b.resistor(input, GROUND, z0);
    b.resistor(out, GROUND, z0);
    b.current(GROUND, input, tone(0., 1e-3, 0.)?);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 2)?;
    let psd = c.hb_pnoise(&orbit, F0 / 3., out, |_, _| Ok(vec![]))?;
    // Only the lossy line contributes. The matched delay preserves its power.
    close(
        psd.output_psd,
        KB * TEMP * z0 * (1. - (-0.4_f64).exp()),
        1e-10,
    );
    Ok(())
}

#[test]
fn growing_delayed_reflections_have_no_stationary_noise() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let z = b.node("z");
    let z0 = 50.;
    b.tline(crate::Tline {
        p1: a,
        n1: GROUND,
        p2: z,
        n2: GROUND,
        z0,
        td: T / 8.,
    })?;
    // The negative conductance gives reflection +3. The passive load
    // reflects +1/2, so the wave grows by 3/2 on each round trip.
    b.vccs(a, GROUND, a, GROUND, -0.5 / z0);
    b.resistor(z, GROUND, 3. * z0);
    b.current(GROUND, a, tone(0., 1e-3, 0.)?);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 2)?;
    let err = c
        .hb_pnoise(&orbit, F0 / 3., z, |_, _| {
            panic!("integrated unstable noise")
        })
        .unwrap_err();
    assert!(err.to_string().contains("wave feedback"), "{err}");
    Ok(())
}
