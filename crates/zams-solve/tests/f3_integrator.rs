use std::f64::consts::TAU;
use zams_solve::{
    parse_spice_str, CircuitBuilder, Config, Method, Result, Simulator, Switch, GROUND,
};

fn fixed(method: Method, h: f64) -> Config {
    Config {
        method,
        adaptive: false,
        initial_step: h,
        max_step: h,
        ..Config::default()
    }
}

#[test]
fn netlist_gear_uses_nonuniform_charge_history_and_restarts() -> Result<()> {
    let deck = parse_spice_str(
        "Gear RC\n.option method=GEAR\nR1 v 0 1\nC1 v 0 1\n.ic V(v)=1\n.tran 1 2\n.end",
        None,
    )?;
    let cfg = deck.transient_config()?;
    assert_eq!(cfg.method, Method::Gear2);
    let c = unsafe { deck.build_circuit()? }; // Built-in R and C only.
    let v = c.node("v").unwrap();
    let mut s = Simulator::new(c, fixed(cfg.method, 1.), vec![], false)?;
    assert_eq!(s.step(0.2)?.0.method, Method::BackwardEuler);
    let mark = s.snapshot()?;
    let cp = s.checkpoint(&[])?;
    let run = |s: &mut Simulator| -> Result<u64> {
        let (mut older, mut left, mut previous_h) = (1., 1. / 1.2, 0.2);
        for end in [0.3, 0.475, 0.55, 0.67] {
            let h = end - s.time;
            let r = h / previous_h;
            let expected = ((1. + r).powi(2) * left - r * r * older) / (1. + 2. * r + (1. + r) * h);
            let step = s.step(end)?.0;
            assert_eq!(step.method, Method::Gear2);
            assert_eq!(step.end, end);
            assert!((s.voltage(v) - expected).abs() < 2e-14);
            (older, left, previous_h) = (left, expected, h);
        }
        Ok(s.trajectory_hash)
    };
    let hash = run(&mut s)?;
    s.restore(&mark)?;
    assert_eq!(run(&mut s)?, hash);
    let mut worker = s.worker_clone(&cp)?;
    assert_eq!(run(&mut worker)?, hash);
    s.jump()?;
    assert_eq!(s.step(0.73)?.0.method, Method::BackwardEuler);
    Ok(())
}

#[test]
fn coupled_rc_rejects_the_first_trap_undershoot_after_restart() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("cap");
    let reference = b.node("reference");
    b.voltage(reference, GROUND, zams_solve::Source::Dc(0.));
    b.capacitor(n, reference, 1.);
    b.resistor(n, GROUND, 1.);
    b.ic(n, 1.);
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            adaptive: true,
            ..fixed(Method::SpiceTrap, 3.)
        },
        vec![],
        false,
    )?;
    sim.jump()?;
    let restart = sim.step(3.)?.0;
    assert_eq!(restart.method, Method::BackwardEuler);
    assert!((sim.voltage(n) - 0.25).abs() < 1e-10);
    // On this mesh Trap multiplies the voltage by -1/5, while two
    // half steps both decay towards zero. The first undershoot is spurious.
    sim.step(6.)?;
    assert!(sim.stats.rejection_reasons.ringing > 0);
    assert!((0. ..0.25).contains(&sim.voltage(n)));
    Ok(())
}

#[test]
fn coupled_capacitor_accepts_a_driven_current_reversal_after_restart() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("cap");
    let reference = b.node("reference");
    b.voltage(reference, GROUND, zams_solve::Source::Dc(0.));
    b.capacitor(n, reference, 1.);
    b.current(
        GROUND,
        n,
        zams_solve::Source::Pwl(vec![(0., 2.5), (3., -2.)]),
    );
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            adaptive: true,
            ..fixed(Method::SpiceTrap, 1.)
        },
        vec![],
        false,
    )?;
    assert_eq!(sim.step(1.)?.0.method, Method::BackwardEuler);
    let before = sim.voltage(n);
    // The imposed current falls from 1 to -0.5. Trap and its two half
    // steps integrate the same 0.25 C through the physical turning point.
    let step = sim.step(2.)?.0;
    assert_eq!(step.method, Method::SpiceTrap);
    assert_eq!(step.end, 2.);
    assert!((sim.voltage(n) - before - 0.25).abs() < 1e-10);
    assert_eq!(sim.stats.rejection_reasons.ringing, 0);
    Ok(())
}

#[test]
fn switched_rc_publishes_no_sawtooth() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("cap");
    b.capacitor(n, GROUND, 1e-12);
    b.ic(n, 1.);
    let switch = b.switch(Switch {
        p: n,
        n: GROUND,
        control: None,
        ron: 1.,
        roff: 1e12,
        threshold: 0.,
        hysteresis: 0.,
        on: false,
    });
    let mut s = Simulator::new(
        b.build()?,
        Config {
            atol: 1e-14,
            ..fixed(Method::SpiceTrap, 1e-9)
        },
        vec![],
        false,
    )?;
    s.advance(2e-9)?;
    s.circuit.switch_mut(switch).on = true;
    s.jump()?;
    let mut gear = 0;
    let mut trap_after_gear = false;

    while s.time < 16e-9 {
        let step = s.step(16e-9)?.0;
        gear += usize::from(step.method == Method::Gear2);
        trap_after_gear |= gear > 0 && step.method == Method::SpiceTrap;
        // A quadratic is monotone on the entire interval iff its endpoint
        // derivatives have the same sign; this also checks between mesh points.
        let left = step.node_at(n, 0.);
        let mid = step.node_at(n, 0.5);
        let right = step.node_at(n, 1.);
        let slopes = [4. * mid - 3. * left - right, 3. * right + left - 4. * mid];
        assert!(
            right >= -1e-12 && slopes.iter().all(|&d| d <= 1e-12),
            "nonmonotone capacitor discharge: {step:?}"
        );
    }
    assert!(gear > 0 && trap_after_gear);
    assert!(s.voltage(n).abs() < 1e-12);
    Ok(())
}

#[test]
fn high_q_rlc_tracks_the_analytic_envelope_and_phase_for_1000_cycles() -> Result<()> {
    const Q: f64 = 10_000.;
    let (l, c) = (1e-9_f64, 1e-9_f64);
    let omega = (l * c).sqrt().recip();
    let alpha = omega / (2. * Q);
    let wd = (omega * omega - alpha * alpha).sqrt();
    let period = TAU / wd;
    let mut b = CircuitBuilder::new();
    let v = b.node("tank");
    let i = b.inductor(v, GROUND, l);
    b.capacitor(v, GROUND, c);
    b.resistor(v, GROUND, Q * (l / c).sqrt());
    b.ic(v, 1.);
    let mut s = Simulator::new(
        b.build()?,
        Config {
            method: Method::SpiceTrap,
            rtol: 1e-9,
            initial_step: period / 1024.,
            max_step: period / 64.,
            ..Default::default()
        },
        vec![],
        false,
    )?;
    let (mut max_amp, mut max_phase) = (0.0_f64, 0.0_f64);
    let mut turns = 0;
    let mut prev_sin = 0.;
    let end = 1000. * period;
    while s.time < end {
        s.step(end)?;
        let cos = s.voltage(v) + alpha * l * s.voltage(i);
        let sin = wd * l * s.voltage(i);
        if prev_sin >= 0. && sin < 0. {
            turns += 1;
        }
        prev_sin = sin;
        let phase = sin.atan2(cos) / TAU + turns as f64;
        max_phase = max_phase.max((phase - s.time / period).abs());
        max_amp = max_amp.max((cos.hypot(sin) * (alpha * s.time).exp() - 1.).abs());
    }
    eprintln!("1000-cycle maximum relative amplitude error {max_amp:.8e}, phase error {max_phase:.8e} cycles");
    assert!(max_amp <= 0.002 && max_phase <= 0.01);
    assert_eq!(s.stats.damping_steps, 0);
    Ok(())
}

#[test]
fn adaptive_gear_retries_preserve_nonlinear_charge_and_land_on_corners() -> Result<()> {
    use zams_solve::{NonlinearCapacitor, Source};
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.nonlinear_capacitor(NonlinearCapacitor::new(v, GROUND, 1., 2.));
    b.resistor(v, GROUND, 1.);
    b.current(
        GROUND,
        v,
        Source::Pwl(vec![(0., 0.), (0.31, 0.), (0.6, 1.)]),
    );
    b.ic(v, 0.8);
    let mut s = Simulator::new(
        b.build()?,
        Config {
            adaptive: true,
            rtol: 1e-5,
            ..fixed(Method::Gear2, 0.2)
        },
        vec![],
        false,
    )?;
    let mut previous = None;
    let mut restarted_at_corner = false;
    while s.time < 0.6 {
        let t = s.time;
        let left = s.accepted_charge()[v.0];
        let step = s.step(0.6)?.0;
        let h = s.time - t;
        let delta = s.accepted_charge()[v.0] - left;
        let derivative = if let Some((older_h, older_q)) = previous.filter(|_| t != 0.31) {
            assert_eq!(step.method, Method::Gear2);
            let r = h / older_h;
            ((1. + 2. * r) * delta - r * r * (left - older_q)) / ((1. + r) * h)
        } else {
            assert_eq!(step.method, Method::BackwardEuler);
            restarted_at_corner |= t == 0.31;
            delta / h
        };
        assert!((derivative - s.accepted_qdot()[v.0]).abs() < 1e-9);
        previous = Some((h, left));
    }
    assert!(restarted_at_corner && s.stats.lte_rejected > 0);
    Ok(())
}

#[test]
fn fixed_steps_snap_only_roundoff_sized_endpoint_gaps() -> Result<()> {
    let h = 1e-9;
    for (gap, snap) in [(1e-13, true), (1e-9, false)] {
        let c = zams_solve::parse_netlist("V1 in 0 1\nR1 in 0 1k")?;
        let mut sim = Simulator::new(c, fixed(Method::BackwardEuler, h), vec![], true)?;
        let limit = h * (1. + gap);
        let (step, _) = sim.step(limit)?;
        assert_eq!(step.end, if snap { limit } else { h });
    }
    Ok(())
}
