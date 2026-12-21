//! Independent time-domain Fourier oracles for forced single-tone HB.
#[allow(unused_imports)]
use crate::osdi_dir;
use std::{f64::consts::TAU, sync::Arc};
use zams_solve::{
    floquet::{ForcedOrbit, Shooting},
    passive::{Mode, PassiveModel},
    *,
};

const F0: f64 = 16_777_216.;
const T: f64 = 1. / F0;
const K: usize = 31;

fn sine(dc: f64, amplitude: f64) -> Source {
    Source::Analytic(AnalyticWaveform::parse("sin", &[dc, amplitude, F0], T / 1024., T).unwrap())
}

struct Cubic(Node);
impl DeviceEval for Cubic {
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
        s.f[0] = 0.003 * p.x[0].powi(3);
        s.jf[0] = 0.009 * p.x[0].powi(2);
        EvalFlags::default()
    }
}

fn lumped(cubic: bool) -> Result<(Circuit, Node)> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let input = b.node("in");
    if cubic {
        b.voltage(input, GROUND, sine(0.3, 0.7));
        b.device(Box::new(Cubic(out)));
    } else {
        b.voltage(input, GROUND, sine(0.35, 0.22));
        b.diode(out, GROUND, 1e-9, 0.035);
    }
    b.resistor(input, out, 1000.);
    b.capacitor(out, GROUND, 0.5e-12);
    Ok((b.build()?, out))
}

fn sim(c: Circuit, samples: usize, method: Method) -> Result<Simulator> {
    let dt = T / samples as f64;
    Simulator::new(
        c,
        Config {
            initial_step: dt,
            max_step: dt,
            adaptive: false,
            method,
            ..Config::default()
        },
        vec![],
        true,
    )
}

fn compare(hb: &HarmonicBalance, out: Node, values: &[f64], tol: f64) {
    let mut worst = 0_f64;
    assert!(hb.harmonics.len() >= 10);
    for (h, block) in hb.harmonics.iter().take(10).enumerate() {
        let mut reference = Complex64::default();
        for (m, &v) in values.iter().enumerate() {
            let (s, c) = (-TAU * (m * h) as f64 / values.len() as f64).sin_cos();
            reference += Complex64::new(c, s) * (v / values.len() as f64);
        }
        let actual = block[out.0];
        let relative = (actual - reference).abs() / reference.abs();
        worst = worst.max(relative);
        assert!(
            relative <= tol,
            "h={h}: HB={actual:?}, DFT={reference:?}, rel={relative:e}"
        );
    }
    eprintln!(
        "{}: max relative Fourier error {worst:e}",
        std::thread::current().name().unwrap_or("HB")
    );
}

fn reproducible(c: &Circuit) -> Result<HarmonicBalance> {
    let (hb, count) = c.harmonic_balance_counted(F0, K)?;
    assert_eq!(hb.fft_size, 128);
    c.set_osdi_workers(20);
    let (parallel, parallel_count) = c.harmonic_balance_counted(F0, K)?;
    assert_eq!(count, parallel_count);
    for (a, b) in hb
        .harmonics
        .iter()
        .flatten()
        .zip(parallel.harmonics.iter().flatten())
    {
        assert_eq!(
            [a.re.to_bits(), a.im.to_bits()],
            [b.re.to_bits(), b.im.to_bits()]
        );
    }
    c.set_osdi_workers(1);
    Ok(hb)
}

fn shooting(c: Circuit, out: Node) -> Result<()> {
    let hb = reproducible(&c)?;
    let samples = 2048;
    let s = sim(c, samples, Method::TrBdf2)?;
    let orbit = ForcedOrbit::shoot(
        &s,
        Shooting {
            period: T,
            max_newton: 8,
            atol: 1e-12,
            rtol: 1e-10,
        },
    )?;
    let values: Vec<_> = orbit
        .samples()
        .take_while(|(t, _)| *t < T)
        .enumerate()
        .map(|(m, (t, x))| {
            assert_eq!(t, T * m as f64 / samples as f64);
            x[out.0]
        })
        .collect();
    assert_eq!(samples, values.len());
    compare(&hb, out, &values, 1e-4);
    Ok(())
}

#[test]
fn diode_rectifier_vs_shooting() -> Result<()> {
    let (c, out) = lumped(false)?;
    shooting(c, out)
}
#[test]
fn cubic_conductance_vs_shooting() -> Result<()> {
    let (c, out) = lumped(true)?;
    shooting(c, out)
}

#[test]
fn psp103_common_source_vs_shooting() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("PSP103 HB test skipped because the model bundle is unavailable");
        return Ok(());
    }
    let deck = format!("PSP103 common source\n.include \"{}\"\n.option temp=27 reltol=1e-9 abstol=1e-15 vntol=1e-11\nVdd rail 0 1.2\nVin gate 0 SIN(0.55 0.14 {F0})\nRd rail out 3k\nCo out 0 20f\nN1 out gate 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2\n.control\npre_osdi {}\ntran 1p 100n\n.endc\n.end", root.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod").display(), root.join("osdi/psp103.osdi").display());
    let c = unsafe { parse_spice_str(&deck, None)?.build_circuit()? };
    let out = c.node("out").unwrap();
    shooting(c, out)?;
    Ok(())
}

fn distributed(passive: bool) -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [src, a, out] = ["src", "a", "out"].map(|name| b.node(name));
    b.voltage(src, GROUND, sine(0.45, 0.25));
    b.resistor(src, a, 52.);
    if passive {
        let model = PassiveModel::from_modes(
            vec![T / 64., T / 32.],
            vec![0., 0.8, 0.8, 0.],
            vec![Mode {
                pole: Complex64::new(-12. * TAU * F0, 0.),
                residue: vec![
                    Complex64::default(),
                    Complex64::new(0.1, 0.),
                    Complex64::new(0.1, 0.),
                    Complex64::default(),
                ],
            }],
        )?;
        b.passive_nport(&[(a, GROUND, 50.), (out, GROUND, 50.)], Arc::new(model))?;
    } else {
        b.tline(Tline {
            p1: a,
            n1: GROUND,
            p2: out,
            n2: GROUND,
            z0: 50.,
            td: T / 16.,
        })?;
    }
    b.resistor(out, GROUND, 100.);
    b.diode(out, GROUND, 1e-9, 0.03);
    let c = b.build()?;
    let hb = reproducible(&c)?;
    let samples = 2048;
    let mut s = sim(c, samples, Method::SpiceTrap)?;
    s.advance(12. * T)?;
    let mut values = Vec::with_capacity(samples);
    for m in 0..samples {
        s.advance(12. * T + T * m as f64 / samples as f64)?;
        values.push(s.x[out.0]);
    }
    compare(&hb, out, &values, 1e-3);
    Ok(())
}

#[test]
fn tline_diode_vs_settled_transient() -> Result<()> {
    distributed(false)
}
#[test]
fn passive_diode_vs_settled_transient() -> Result<()> {
    distributed(true)
}

#[test]
fn validates_order_forcing_and_truncation() -> Result<()> {
    let (c, _) = lumped(false)?;
    for (f, k) in [(0., 1), (f64::NAN, 1), (F0, 0), (F0, 32)] {
        assert!(c.harmonic_balance(f, k).is_err());
    }
    assert!(c
        .harmonic_balance(F0, 1)
        .unwrap_err()
        .to_string()
        .contains("truncation"));
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.current(out, GROUND, Source::Dc(1.));
    assert!(b
        .build()?
        .harmonic_balance(F0, 9)
        .unwrap_err()
        .to_string()
        .contains("autonomous"));
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.current(out, GROUND, sine(0., 1.));
    b.current(
        out,
        GROUND,
        Source::Analytic(AnalyticWaveform::parse("sin", &[0., 1., 2. * F0], T, T)?),
    );
    assert!(b
        .build()?
        .harmonic_balance(F0, 9)
        .unwrap_err()
        .to_string()
        .contains("single-tone"));
    Ok(())
}

#[test]
fn rejects_discontinuous_devices_and_analysis_controls() -> Result<()> {
    for feature in ["switches", "transitions", "drivers"] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.current(GROUND, p, sine(0., 1.));
        b.resistor(p, GROUND, 1.);
        match feature {
            "switches" => {
                b.switch(Switch {
                    p,
                    n: GROUND,
                    control: None,
                    ron: 1.,
                    roff: 1e9,
                    threshold: 0.,
                    hysteresis: 0.,
                    on: true,
                });
            }
            "transitions" => {
                b.transition_voltage(p, GROUND, 0., 0., 1e-12, 1e-12)?;
            }
            _ => {
                b.l2e(SsL2e::new(p, p, GROUND, 50., api::Coupling::Sense));
            }
        }
        let error = b.build()?.harmonic_balance(F0, 9).unwrap_err();
        assert!(error.to_string().contains(feature), "{error}");
    }
    let (c, _) = lumped(false)?;
    let mut sim = Simulator::new(
        c,
        Config {
            white_noise_seed: Some(7),
            method: Method::SpiceTrap,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    assert!(sim
        .circuit
        .harmonic_balance(F0, 9)
        .unwrap_err()
        .to_string()
        .contains("noise"));
    sim.config.white_noise_seed = None;
    sim.config.tral = Some(TralConfig::default());
    assert!(sim
        .harmonic_balance(F0, 9)
        .unwrap_err()
        .to_string()
        .contains("TRAL"));
    Ok(())
}

#[test]
fn one_harmonic_phased_current_drive() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let source = AnalyticWaveform::parse("sin", &[0.3, 0.1, F0, 0., 0., 30.], T, T)?;
    b.current(GROUND, out, Source::Analytic(source));
    b.resistor(out, GROUND, 2.);
    let c = b.build()?;
    for k in [1, 4, 5, 16, 17, 31] {
        let hb = c.harmonic_balance(F0, k)?;
        assert_eq!(hb.fft_size, (4 * k).next_power_of_two().max(16));
        assert_eq!(hb.harmonics.len(), k + 1);
        assert!((hb.harmonics[0][out.0] - Complex64::new(0.6, 0.)).abs() < 1e-14);
        assert!(
            (hb.harmonics[1][out.0] - Complex64::new(0.05, -0.05 * 3_f64.sqrt())).abs() < 1e-14
        );
    }
    Ok(())
}

#[test]
fn linear_rc_preserves_a_fundamental_below_one_ulp_of_bias() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.current(GROUND, out, sine(1., 1e-18));
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, 1. / (TAU * F0));
    let hb = b.build()?.harmonic_balance(F0, 2)?;
    assert_eq!(hb.harmonics[0][out.0], Complex64::new(1., 0.));
    let expected = Complex64::new(0., -0.5e-18) / Complex64::new(1., 1.);
    assert!((hb.harmonics[1][out.0] - expected).abs() <= 1e-14 * expected.abs());
    assert_eq!(hb.harmonics[2][out.0], Complex64::default());
    Ok(())
}

#[test]
fn matched_line_transmits_a_fundamental_below_one_ulp_of_bias() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [src, input, out] = ["src", "in", "out"].map(|name| b.node(name));
    b.voltage(src, GROUND, sine(1., 1e-18));
    b.resistor(src, input, 50.);
    b.tline(Tline {
        p1: input,
        n1: GROUND,
        p2: out,
        n2: GROUND,
        z0: 50.,
        td: T / 8.,
    })?;
    b.resistor(out, GROUND, 50.);
    let hb = b.build()?.harmonic_balance(F0, 2)?;
    // A matched source halves the incident voltage. The line delays it by T/8.
    let (s, c) = (-TAU / 8.).sin_cos();
    let expected = Complex64::new(0., -0.25e-18) * Complex64::new(c, s);
    assert!((hb.harmonics[0][out.0].re - 0.5).abs() < 1e-14);
    assert!((hb.harmonics[1][out.0] - expected).abs() <= 1e-14 * expected.abs());
    assert_eq!(hb.harmonics[2][out.0], Complex64::default());
    Ok(())
}

#[test]
fn small_current_scale_preserves_finite_output_swing() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1e18);
    b.current(GROUND, out, sine(0., 1e-20));
    let hb = b.build()?.harmonic_balance(F0, 1)?;
    assert!((hb.harmonics[1][out.0] - Complex64::new(0., -0.005)).abs() < 1e-15);
    Ok(())
}

#[test]
fn cancelling_dc_sources_preserve_one_volt_peak_fundamental() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1e12);
    b.current(out, GROUND, Source::Dc(1.));
    b.current(GROUND, out, Source::Dc(1.));
    b.current(GROUND, out, sine(0., 1e-12));
    let hb = b.build()?.harmonic_balance(F0, 2)?;
    assert!(hb.harmonics[0][out.0].abs() < 1e-14);
    assert!((hb.harmonics[1][out.0] - Complex64::new(0., -0.5)).abs() < 1e-14);
    assert!(hb.harmonics[2][out.0].abs() < 1e-14);
    Ok(())
}

#[test]
fn detects_narrow_conduction_between_staggered_samples() -> Result<()> {
    struct Conduction(Node);
    impl DeviceEval for Conduction {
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
            let overdrive = (p.x[0] - 0.998).max(0.);
            s.f[0] = 1e6 * overdrive.powi(2);
            s.jf[0] = 2e6 * overdrive;
            EvalFlags::default()
        }
    }

    // The peak current is 4 A, but all 32 staggered samples for K=2
    // see voltages at or below cos(5.625 degrees) and zero current.
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let source = AnalyticWaveform::parse("sin", &[0., 1., F0, 0., 0., 5.625], T, T)?;
    b.voltage(out, GROUND, Source::Analytic(source));
    b.device(Box::new(Conduction(out)));
    let error = b.build()?.harmonic_balance(F0, 2).unwrap_err();
    assert!(error.to_string().contains("harmonic truncation"), "{error}");
    Ok(())
}

#[allow(unused_imports)]
use crate::auto_hb;

#[test]
fn injection_locked_divider_hb_and_shooting() -> Result<()> {
    // z' = (i + 0.2(1-|z|²))z + 0.1 exp(2it) conj(z). The two locked
    // phases have z = ±sqrt(1.5) exp(it), distinct from the pump-only root.
    struct Divider([Node; 4]);
    impl DeviceEval for Divider {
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
            true
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let (x, y, u, v) = (p.x[0], p.x[1], p.x[2], p.x[3]);
            let a = 0.2 * (x * x + y * y - 1.);
            let d = 0.4 * x * y - 0.1 * v;
            s.f[0] = a * x + y - 0.1 * (u * x + v * y);
            s.f[1] = a * y - x - 0.1 * (v * x - u * y);
            s.jf[..8].copy_from_slice(&[
                a + 0.4 * x * x - 0.1 * u,
                d + 1.,
                -0.1 * x,
                -0.1 * y,
                d - 1.,
                a + 0.4 * y * y + 0.1 * u,
                0.1 * y,
                -0.1 * x,
            ]);
            Default::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let nodes @ [x, y, u, v] = ["x", "y", "u", "v"].map(|n| b.node(n));
    for n in [x, y] {
        b.capacitor(n, GROUND, 1.);
    }
    for (n, phase) in [(u, 90.), (v, 0.)] {
        b.resistor(n, GROUND, 1.);
        b.current(
            GROUND,
            n,
            Source::Analytic(AnalyticWaveform::parse(
                "sin",
                &[0., 1., 2. / TAU, 0., 0., phase],
                0.01,
                TAU,
            )?),
        );
    }
    b.device(Box::new(Divider(nodes)));
    b.ic(x, 1.06);
    b.ic(u, 0.25);
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let c = circuit.worker_clone()?;
        c.set_osdi_workers(osdi_workers);
        let mut seed = [Complex64::default(); 4];
        seed[0].re = 0.5;
        seed[1].im = -0.5;
        let (hb, steps) = c.harmonic_balance_divider(1. / TAU, 15, 2, &seed)?;
        assert!((2. * hb.harmonics[1][0].re - 1.5_f64.sqrt()).abs() < 1e-9);
        let sim = Simulator::new(
            c,
            Config {
                initial_step: TAU / 256.,
                max_step: TAU / 256.,
                adaptive: false,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            false,
        )?;
        let orbit = ForcedOrbit::shoot(
            &sim,
            Shooting {
                period: TAU,
                max_newton: 2,
                atol: 1e-10,
                rtol: 1e-9,
            },
        )?;
        assert!((orbit.samples().next().unwrap().1[0] - 1.5_f64.sqrt()).abs() < 1e-4);
        let bits = hb
            .harmonics
            .iter()
            .flatten()
            .flat_map(|z| [z.re, z.im])
            .chain(orbit.samples().flat_map(|(_, s)| s.iter().copied()))
            .map(f64::to_bits)
            .collect::<Vec<_>>();
        assert!(orbit.newton_iterations() > 2 && orbit.closure_error() <= 1.);
        Ok((bits, steps, orbit.newton_iterations()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn periodic_pulse_harmonics_follow_delayed_asymmetric_edges() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let out = b.node("out");
    let pulse = Source::Pulse(PulseWaveform {
        lo: -0.2,
        hi: 0.8,
        delay: 3. * T / 32.,
        rise: T / 16.,
        width: 7. * T / 32.,
        fall: T / 8.,
        period: T,
    });
    b.voltage(input, GROUND, pulse.clone());
    b.resistor(input, out, 1.);
    b.capacitor(out, GROUND, T / TAU);
    let c = b.build()?;
    let hb = reproducible(&c)?;
    // Integrate the piecewise-linear source by a fine periodic trapezoid
    // rule with every corner on the grid, then apply the RC transfer.
    let n = 8192;
    for (h, block) in hb.harmonics.iter().enumerate() {
        let mut sum = Complex64::default();
        for i in 0..n {
            let t = T * i as f64 / n as f64;
            let (s, c) = (-TAU * h as f64 * t / T).sin_cos();
            sum += Complex64::new(c, s) * pulse.value(t);
        }
        // Linear interpolation of adjacent samples contributes sinc².
        let u = 0.5 * TAU * h as f64 / n as f64;
        let sinc = if h == 0 { 1. } else { u.sin() / u };
        let expected = sum * (sinc * sinc / n as f64);
        assert!((block[input.0] - expected).abs() < 2e-13, "h={h}");
        let filtered = expected / Complex64::new(1., h as f64);
        assert!((block[out.0] - filtered).abs() < 2e-13, "h={h}");
    }
    Ok(())
}

#[test]
fn periodic_pulse_and_sine_on_independent_axes() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let f2 = F0 * 1.01;
    b.current(GROUND, out, sine(0., 0.4));
    b.current(
        GROUND,
        out,
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 1.,
            delay: 0.,
            rise: 0.5 / f2,
            width: 0.,
            fall: 0.5 / f2,
            period: 1. / f2,
        }),
    );
    b.resistor(out, GROUND, 1.);
    let c = b.build()?;
    let solve = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance_qp(F0, f2, QpLattice::Diamond { order: 5 })?;
        for (&(a, b), block) in hb.indices.iter().zip(&hb.harmonics) {
            let expected = match (a, b) {
                (0, 0) => Complex64::new(0.5, 0.),
                (1, 0) => Complex64::new(0., -0.2),
                (0, h) if h % 2 == 1 => Complex64::new(-8. / (TAU * f64::from(h)).powi(2), 0.),
                _ => Complex64::default(),
            };
            assert!((block[out.0] - expected).abs() < 1e-13, "({a},{b})");
        }
        Ok(hb
            .harmonics
            .iter()
            .flatten()
            .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
            .collect::<Vec<_>>())
    };
    assert_eq!(solve(1)?, solve(4)?);
    Ok(())
}
