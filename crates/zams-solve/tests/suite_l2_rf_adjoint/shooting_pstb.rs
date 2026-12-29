use std::f64::consts::TAU;
use zams_solve::{
    floquet::{ForcedOrbit, PstbReport, Shooting},
    linear::Backend,
    Circuit, CircuitBuilder, Complex64 as Z, Config, DeviceEval, EvalFlags, EvalPoint, LocalStamp,
    Method, Node, Result, Simulator, Source, Switch, GROUND,
};

fn shoot(circuit: &Circuit, method: Method, period: f64, intervals: usize) -> Result<ForcedOrbit> {
    let h = period / intervals as f64;
    let sim = Simulator::new(
        circuit.clone(),
        Config {
            method,
            initial_step: h,
            max_step: h,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        false,
    )?;
    ForcedOrbit::shoot(
        &sim,
        Shooting {
            period,
            atol: 1e-10,
            rtol: 1e-8,
            max_newton: 8,
        },
    )
}

fn compare_workers(a: &PstbReport, b: &PstbReport) {
    let bits = |z: Z| [z.re.to_bits(), z.im.to_bits()];
    assert_eq!(a.max_omega_h, b.max_omega_h);
    assert_eq!(a.points.len(), b.points.len());
    for (a, b) in a.points.iter().zip(&b.points) {
        assert_eq!(a.frequency_hz.to_bits(), b.frequency_hz.to_bits());
        assert_eq!(bits(a.return_ratio), bits(b.return_ratio));
    }
    assert_eq!(a.multipliers.len(), b.multipliers.len());
    for (&a, &b) in a.multipliers.iter().zip(&b.multipliers) {
        assert_eq!(bits(a), bits(b));
    }
}

#[test]
fn pstb_opens_only_the_probe_in_a_series_supply() -> Result<()> {
    let grid = [0., 0.125, 0.25, 1.];
    for pins in ["rail tap", "tap rail"] {
        let orbit = |load: &str| {
            let circuit = zams_solve::parse_netlist(&format!(
                "Vdd supply 0 1\nVmeter rail supply 0\nVprobe {pins} 0\nR1 tap x 1\n{load}"
            ))?;
            shoot(&circuit, Method::TrBdf2, 1., 16)
        };
        // The meter keeps rail fixed. Without a separate clamp at tap,
        // the resistor would have two floating terminals in the remainder.
        let passive = orbit("")?;
        let report = passive.pstb(&grid, "Vprobe")?;
        compare_workers(&report, &passive.pstb_with_workers(&grid, "Vprobe", 4)?);
        assert!(report.points.iter().all(|p| p.return_ratio == Z::default()));

        // With tap grounded, the load has a growing pole at +0.25 / s.
        let growing = orbit("C1 x 0 1\nG1 0 x x 0 1.25")?;
        assert!(matches!(
            growing.pstb(&grid, "Vprobe"),
            Err(zams_solve::api::AmsError::UnstableProbeRemainder)
        ));
    }
    Ok(())
}

#[test]
fn zero_gmin_default_off_switch_is_supported_by_pstb() -> Result<()> {
    let mut circuit = zams_solve::parse_netlist(
        ".options gmin=0
Vprobe p n 0
R1 p 0 1
R2 n 0 1
S1 p 0 n 0 sm
.model sm sw(vt=1)",
    )?;
    // Forced shooting requires a fixed switch state.
    circuit.switch_mut(0).control = None;
    let orbit = shoot(&circuit, Method::TrBdf2, 1., 8)?;
    let grid = [0., 0.25, 1.];
    let report = orbit.pstb(&grid, "vprobe")?;
    compare_workers(&report, &orbit.pstb_with_workers(&grid, "vprobe", 20)?);
    assert!(report.points.iter().all(|p| p.return_ratio.is_finite()));
    Ok(())
}

#[test]
fn bilateral_lti_parity_for_both_orientations_and_integrators() -> Result<()> {
    // Both directions contribute. A capacitor across the probe carries a
    // current only in the voltage experiment. The shunt adds a separate pole.
    for reversed in [false, true] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let n = b.node("n");
        b.resistor(p, GROUND, 2.);
        b.resistor(n, GROUND, 1.);
        b.capacitor(p, n, 0.12);
        b.capacitor(n, GROUND, 0.3);
        b.vccs(p, GROUND, n, GROUND, 0.75);
        b.vccs(n, GROUND, p, GROUND, -0.125);
        let (a, z) = if reversed { (n, p) } else { (p, n) };
        b.named_voltage("Vloop", a, z, Source::Dc(0.), Z::new(9., 4.))?;
        b.named_current("Iinput", GROUND, p, Source::Dc(0.), Z::new(31., -2.))?;
        let circuit = b.build()?;
        let grid: Vec<_> = [3.5, 0., 0.0625, 8.3, 0.25, 1., 0.125].repeat(3);
        let expected = circuit.stb_sweep(&grid, "vloop", &Backend::Auto)?;
        for method in [Method::BackwardEuler, Method::TrBdf2] {
            let orbit = shoot(&circuit, method, 1., 32)?;
            if method == Method::BackwardEuler {
                assert!(orbit
                    .pstb(&grid, "VLOOP")
                    .unwrap_err()
                    .to_string()
                    .contains("TR-BDF2"));
                continue;
            }
            let serial = orbit.pstb(&grid, "VLOOP")?;
            compare_workers(&serial, &orbit.pstb_with_workers(&grid, "vloop", 20)?);
            assert_eq!(serial.multipliers.len(), 3);
            for (i, (actual, oracle)) in serial.points.iter().zip(&expected).enumerate() {
                let w = TAU * grid[i];
                let analytic = Z::new(0.625, -0.24 * w) / Z::new(1.5, 0.54 * w);
                assert_eq!(actual.frequency_hz, grid[i]);
                for target in [oracle.return_ratio, analytic] {
                    assert!(
                        (actual.return_ratio - target).abs() <= 1e-9,
                        "{actual:?} vs {target:?}"
                    );
                }
            }
        }
    }
    Ok(())
}

// The two open-port diagonals are 1 S. Three unilateral RC stages give
// Ypn = 2k/(1+s)^3 and Ynp = 0, hence T = k/(1+s)^3. At w = sqrt(3)
// the phase is -180 degrees. The closed-loop pole pair crosses at k = 8.
fn three_pole_loop(gain: f64) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.resistor(p, GROUND, 1.);
    b.resistor(n, GROUND, 1.);
    let mut previous = n;
    for name in ["x", "y", "z"] {
        let x = b.node(name);
        b.resistor(x, GROUND, 1.);
        b.capacitor(x, GROUND, 1.);
        b.vccs(GROUND, x, previous, GROUND, 1.);
        previous = x;
    }
    b.vccs(p, GROUND, previous, GROUND, 2. * gain);
    b.named_voltage("probe", p, n, Source::Dc(0.), Z::default())?;
    b.build()
}

#[test]
fn gain_margin_zero_and_unit_floquet_pair_cross_together() -> Result<()> {
    let crossover = 3_f64.sqrt() / TAU;
    // Bracket the phase crossing. At critical gain a closed-loop injection
    // exactly on the pole has no finite steady-state response.
    let grid = [crossover * (1. - 1e-6), crossover * (1. + 1e-6)];
    for gain in [7.2_f64, 8., 8.8] {
        let period = 0.125;
        let orbit = shoot(&three_pole_loop(gain)?, Method::TrBdf2, period, 256)?;
        let report = orbit.pstb(&grid, "probe")?;
        compare_workers(&report, &orbit.pstb_with_workers(&grid, "probe", 20)?);
        let [lo, hi] = [report.points[0].return_ratio, report.points[1].return_ratio];
        assert!(lo.im < 0. && hi.im > 0. && lo.re < 0. && hi.re < 0.);
        let at_crossing = lo.re - lo.im * (hi.re - lo.re) / (hi.im - lo.im);
        let gm_db = -20. * (-at_crossing).log10();
        assert!((gm_db - 20. * (8. / gain).log10()).abs() < 1e-9, "{gm_db}");
        let dominant = report.multipliers[0];
        assert!(dominant.im.abs() > 0.1);
        assert!((dominant - report.multipliers[1].conj()).abs() < 1e-10);
        let radius = dominant.abs();
        let analytic_radius = (period * (0.5 * gain.cbrt() - 1.)).exp();
        assert!(
            (radius - analytic_radius).abs() < 1e-9,
            "radius {radius} at k={gain}"
        );
        if gain == 8. {
            assert!(gm_db.abs() < 1e-9 && (radius - 1.).abs() < 1e-9);
        } else {
            assert_eq!(gm_db > 0., gain < 8.);
            assert_eq!(radius < 1., gain < 8.);
        }
    }
    Ok(())
}

#[test]
fn rejects_be_mesh_that_damps_an_unstable_loop() -> Result<()> {
    // The unstable continuous pole pair of this loop lies inside the
    // discrete BE stability region at h=1/8 s.
    let orbit = shoot(&three_pole_loop(8.8)?, Method::BackwardEuler, 4., 32)?;
    let err = orbit.pstb_with_workers(&[0.25], "probe", 2).unwrap_err();
    assert!(err.to_string().contains("Backward Euler"), "{err}");
    Ok(())
}

// Periodic shunt conductance and an independent growing storage mode.
struct Modulation([Node; 2]);
impl DeviceEval for Modulation {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn forcing_tones(&self) -> (&[f64], bool) {
        (&[1.], true)
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let wave = (TAU * p.time).cos();
        for (i, g) in [2. + 1.5 * wave, -0.25 + 0.3 * wave]
            .into_iter()
            .enumerate()
        {
            s.f[i] = g * p.x[i];
            s.jf[3 * i] = g;
        }
        EvalFlags::default()
    }
}

#[test]
fn periodic_projection_and_hidden_unstable_mode_use_the_same_mesh() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    let hidden = b.node("hidden");
    b.resistor(n, GROUND, 1.);
    b.vccs(p, GROUND, n, GROUND, 0.5);
    b.capacitor(hidden, GROUND, 1.);
    b.device(Box::new(Modulation([p, hidden])));
    b.named_voltage("probe", p, n, Source::Dc(0.), Z::default())?;
    let circuit = b.build()?;
    let orbit = shoot(&circuit, Method::TrBdf2, 1., 64)?;
    let grid: Vec<_> = (0..21).map(|i| 0.25 + i as f64 / 16.).collect();
    let report = orbit.pstb(&grid, "probe")?;
    compare_workers(&report, &orbit.pstb_with_workers(&grid, "probe", 20)?);
    // The common voltage per ampere is 1/(3.5 + 1.5 cos(2πt)). All
    // measured hybrid entries are affine in that voltage. Project first,
    // then form Tian's ratio, using its mean 1/sqrt(3.5² - 1.5²).
    let expected = Z::new(0.5 / (10_f64.sqrt() - 0.5), 0.);
    for point in report.points {
        assert!((point.return_ratio - expected).abs() < 1e-9, "{point:?}");
    }
    let mut previous = 0.;
    let mut mu = 1.;
    for (t, _) in orbit.samples().skip(1) {
        let gamma = 2. - 2_f64.sqrt();
        let k = 2. / (gamma * (t - previous));
        let w = 1. / (gamma * (2. - gamma));
        let g = |time: f64| -0.25 + 0.3 * (TAU * time).cos();
        let middle = (k - g(previous)) / (k + g(previous + gamma * (t - previous)));
        mu *= k * (w * middle + 1. - w) / (k + g(t));
        previous = t;
    }
    assert!(mu > 1.25);
    assert_eq!(report.multipliers.len(), 4);
    assert!((report.multipliers[0] - Z::new(mu, 0.)).abs() < 1e-12);
    assert!(report.multipliers[1..].iter().all(|&mu| mu == Z::default()));
    Ok(())
}

#[test]
fn rejects_invalid_probes_frequencies_and_switches() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.resistor(p, GROUND, 1.);
    b.resistor(n, GROUND, 1.);
    b.named_voltage("probe", p, n, Source::Dc(0.), Z::default())?;
    b.named_current("current", n, GROUND, Source::Dc(0.), Z::default())?;
    for (name, source) in [
        ("grounded", Source::Dc(0.)),
        ("biased", Source::Dc(0.1)),
        (
            "varying",
            Source::Analytic(zams_solve::AnalyticWaveform::parse(
                "sin",
                &[0., 1., 1.],
                0.01,
                1.,
            )?),
        ),
    ] {
        let a = b.node(name);
        let z = if name == "grounded" { GROUND } else { n };
        b.named_voltage(name, a, z, source, Z::default())?;
    }
    let orbit = shoot(&b.build()?, Method::TrBdf2, 1., 16)?;
    for name in ["grounded", "biased", "varying", "current", "missing"] {
        assert!(orbit.pstb(&[1.], name).is_err(), "{name}");
    }
    for hz in [f64::NAN, f64::INFINITY, -0.1, 40.] {
        assert!(orbit.pstb(&[hz], "probe").is_err(), "{hz}");
    }
    for workers in [0, 21] {
        assert!(orbit.pstb_with_workers(&[1.], "probe", workers).is_err());
    }

    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.resistor(p, GROUND, 1.);
    b.resistor(n, GROUND, 1.);
    b.named_voltage("probe", p, n, Source::Dc(0.), Z::default())?;
    b.branch_switch(Switch {
        p,
        n: GROUND,
        ron: 0.,
        roff: f64::INFINITY,
        control: Some((n, GROUND)),
        on: false,
        threshold: 0.5,
        hysteresis: 0.,
    });
    let error = shoot(&b.build()?, Method::TrBdf2, 1., 16).err().unwrap();
    assert!(error.to_string().contains("forced shooting"), "{error}");
    Ok(())
}

#[test]
fn cap_counts_algebraic_unknowns_and_includes_64() -> Result<()> {
    for dim in [64, 65] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let n = b.node("n");
        b.named_voltage("probe", p, n, Source::Dc(0.), Z::default())?;
        b.resistor(p, GROUND, 1.);
        b.resistor(n, GROUND, 1.);
        for _ in 3..dim {
            let x = b.private_node();
            b.resistor(x, GROUND, 1.);
        }
        let orbit = shoot(&b.build()?, Method::TrBdf2, 1., 4)?;
        if dim == 64 {
            let report = orbit.pstb(&[0.25], "probe")?;
            assert_eq!(report.multipliers, vec![Z::default(); dim]);
            assert_eq!(report.points[0].return_ratio, Z::default());
        } else {
            assert!(orbit.pstb(&[0.25], "missing").is_err());
            let report = orbit.pstb(&[0.25], "probe")?;
            assert!(!report.complete);
            assert_eq!(report.multipliers, vec![Z::default(); 8]);
            assert_eq!(report.residuals.len(), 8);
        }
    }
    Ok(())
}

#[test]
fn high_bilateral_gain_preserves_the_small_branch_response() -> Result<()> {
    for (resistance, min_gain) in [("10meg", 4.99e6), ("1t", 4.99e11)] {
        for ports in ["p n", "n p"] {
            let circuit = zams_solve::parse_netlist(&format!(
                "Rp p 0 {resistance}\nRn n 0 {resistance}\nG1 p 0 n 0 1\nG2 n 0 p 0 1e-14\nVprobe {ports} 0"
            ))?;
            let reference = circuit.stb_sweep(&[1.], "Vprobe", &Backend::Auto)?[0].return_ratio;
            let orbit = shoot(&circuit, Method::TrBdf2, 1., 8)?;
            let ratio = orbit.pstb(&[1.], "Vprobe")?.points[0].return_ratio;
            assert!(reference.re > min_gain);
            assert_eq!(ratio.im, reference.im);
            assert!(
                (ratio - reference).abs() <= 1e-9,
                "{ports}: {ratio:?} vs {reference:?}"
            );
        }
    }
    Ok(())
}

#[test]
fn undefined_tian_ratio_fails_even_when_both_pac_experiments_are_regular() -> Result<()> {
    // Ypp = 1, Ynn = -1, Ypn = 1. The closed probe has unit total
    // conductance, while the sum of the open-port diagonals is exactly zero.
    let circuit =
        zams_solve::parse_netlist("Rp p 0 1\nGn n 0 n 0 -1\nGcross p 0 n 0 1\nVprobe p n 0")?;
    let orbit = shoot(&circuit, Method::TrBdf2, 1., 8)?;
    assert!(orbit
        .pstb(&[1.], "Vprobe")
        .unwrap_err()
        .to_string()
        .contains("undefined"));
    Ok(())
}

#[test]
fn externally_sensed_probe_current_invalidates_both_injection_experiments() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.resistor(p, GROUND, 1.);
    b.resistor(n, GROUND, 1.);
    let branch = b.named_voltage("probe", p, n, Source::Dc(0.), Z::default())?;
    // Unity CCCS controlled by I(probe). Moving the current injection from
    // p to n changes the common voltage from 1/3 V to 2/3 V.
    b.vccs(p, GROUND, branch, GROUND, 1.);
    let circuit = b.build()?;
    let orbit = shoot(&circuit, Method::TrBdf2, 1., 8)?;
    for e in [
        orbit.pstb(&[0.], "probe").unwrap_err(),
        circuit
            .stb_sweep(&[0.], "probe", &Backend::Auto)
            .unwrap_err(),
        circuit
            .directed_stb_sweep(&[0.], "probe", &Backend::Auto)
            .unwrap_err(),
    ] {
        assert!(e.to_string().contains("branch current"), "{e}");
    }
    Ok(())
}

#[test]
fn dynamic_periodic_shunt_converges_with_mesh_refinement() -> Result<()> {
    // The conductance excursion lies between accepted stages on the coarse
    // mesh. Its observed Jacobians all match a static RC circuit there.
    struct Shunt(Node);
    impl DeviceEval for Shunt {
        fn nodes(&self) -> &[Node] {
            std::slice::from_ref(&self.0)
        }
        fn forcing_tones(&self) -> (&[f64], bool) {
            (&[1.], true)
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let t = p.time.fract();
            let g = if t < 1. / 64. {
                2. * (64. * std::f64::consts::PI * t).sin().powi(2)
            } else {
                0.
            };
            s.f[0] = g * p.x[0];
            s.jf[0] = g;
            EvalFlags::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.resistor(p, GROUND, 1.);
    b.resistor(n, GROUND, 1.);
    b.capacitor(p, GROUND, 0.3);
    b.vccs(p, GROUND, n, GROUND, 0.5);
    b.device(Box::new(Shunt(p)));
    b.named_voltage("probe", p, n, Source::Dc(0.), Z::default())?;
    let c = b.build()?;
    let response = |intervals| -> Result<Z> {
        let orbit = shoot(&c, Method::TrBdf2, 1., intervals)?;
        let report = orbit.pstb(&[2., 0.25], "probe")?;
        let times: Vec<_> = orbit.samples().map(|(t, _)| t).collect();
        let max_h = times.windows(2).map(|t| t[1] - t[0]).fold(0., f64::max);
        assert_eq!(report.max_omega_h, TAU * (2. * max_h));
        Ok(report.points[0].return_ratio)
    };
    let coarse = response(32)?;
    let static_ratio = Z::new(0.5, 0.) / Z::new(2., 2. * TAU * 0.3);
    assert!((coarse - static_ratio).abs() > 1e-4);
    let reference = response(2048)?;
    let err = |n| -> Result<f64> { Ok((response(n)? - reference).abs()) };
    let fine_error = err(512)?;
    assert!(fine_error < err(128)? / 8.);
    assert!(fine_error < 1e-5);
    Ok(())
}
