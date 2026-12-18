use zams_solve::{
    parse_spice_str, CircuitBuilder, Config, DeviceEval, ErrPreset, EvalFlags, EvalPoint,
    LocalStamp, Method, Node, Result, Simulator, GROUND,
};

#[test]
fn deck_presets_parse_as_keywords_and_default_to_moderate() -> Result<()> {
    let config = |option: &str| {
        parse_spice_str(
            &format!("preset\n.param liberal=123\n{option}\nR1 a 0 1\n.tran 1 2\n.end"),
            None,
        )?
        .transient_config()
    };
    for (name, expected) in [
        ("LIBERAL", ErrPreset::Liberal),
        ("moderate", ErrPreset::Moderate),
        ("Conservative", ErrPreset::Conservative),
    ] {
        assert_eq!(
            config(&format!(".options errpreset={name}"))?.errpreset,
            expected
        );
    }
    assert_eq!(config("")?.errpreset, ErrPreset::Moderate);
    assert!(config(".options errpreset=unknown")
        .unwrap_err()
        .to_string()
        .contains("errpreset"));
    Ok(())
}

// The embedded stage interpolation defect for v=t^2 on [0,1] is 1/4.
fn curvature(atol: f64, errpreset: ErrPreset) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let n = b.node("out");
    b.resistor(n, GROUND, 1.);
    b.smooth_current(GROUND, n, |t| (t * t, 2. * t));
    Simulator::new(
        b.build()?,
        Config {
            method: Method::Trapezoidal,
            min_step: 1.,
            initial_step: 1.,
            max_step: 1.,
            atol,
            rtol: 1e-12,
            errpreset,
            ..Default::default()
        },
        vec![],
        true,
    )
}

#[test]
fn presets_change_the_actual_boundary_and_rollback_restores_history() -> Result<()> {
    for (atol, preset, pass) in [
        (0.1, ErrPreset::Liberal, true),
        (0.1, ErrPreset::Moderate, false),
        (0.5, ErrPreset::Moderate, true),
        (0.5, ErrPreset::Conservative, false),
    ] {
        let mut s = curvature(atol, preset)?;
        let snapshot = s.snapshot()?;
        let outcome = s.step(1.);
        if pass {
            outcome?;
            assert_eq!(s.time, 1.);
            assert!(s.stats.failures.is_empty());
        } else {
            let cause = outcome.unwrap_err().to_string();
            assert!(cause.contains("LTE tolerance at minimum step"), "{cause}");
            assert!(
                cause.contains("LTE algebraic interpolation Top-5: out="),
                "{cause}"
            );
            assert_eq!(s.time, 0.);
            assert_eq!(s.stats.failures.len(), 1);
            s.config.adaptive = false;
            s.step(1.)?;
            assert!(s.stats.failures.is_empty());
            s.restore(&snapshot)?;
            assert!(s.stats.failures.is_empty());
            s.config.adaptive = false;
            s.step(1.)?;
            assert!(s.stats.failures.is_empty());
        }
    }
    Ok(())
}

struct Cycle([Node; 1]);

impl DeviceEval for Cycle {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        out.clear(1);
        let x = p.x[0];
        // At positive time Newton on x^3 - 2x + 2 alternates exactly 0,1,0,1.
        (out.f[0], out.jf[0]) = if p.time > 0. {
            (x * x * x - 2. * x + 2., 3. * x * x - 2.)
        } else {
            (x, 1.)
        };
        EvalFlags::default()
    }
}

#[test]
fn terminal_newton_failure_names_the_actual_residual_and_alternating_unknown() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let node = b.node("cycling");
    b.device(Box::new(Cycle([node])));
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let message = sim.step(1e-12).unwrap_err().to_string();
    for expected in [
        "Newton iteration limit",
        "residual Top-5: cycling=1e0",
        "Newton sign-flip oscillation Top-5: cycling=1e0",
    ] {
        assert!(message.contains(expected), "{message}");
    }
    assert_eq!(sim.time, 0.);
    Ok(())
}

#[test]
fn charge_history_identifies_the_rejected_capacitor() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("storage");
    b.resistor(n, GROUND, 1.);
    b.capacitor(n, GROUND, 1.);
    b.smooth_current(GROUND, n, |t| (t.powi(3), 3. * t * t));
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::SpiceTrap,
            min_step: 1.,
            initial_step: 1.,
            max_step: 1.,
            rtol: 1e-6,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.advance(2.)?;
    assert!(sim.stats.failures.is_empty());
    let message = sim.step(3.).unwrap_err().to_string();
    assert!(
        message.contains("LTE charge-curvature Top-5: storage="),
        "{message}"
    );
    assert_eq!(sim.time, 2.);
    Ok(())
}
