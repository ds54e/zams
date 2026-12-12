use super::*;
use NortonDirection::{Both, Fall, Rise};

fn config(h: f64) -> Config {
    Config {
        adaptive: false,
        initial_step: h,
        max_step: h,
        ..Config::default()
    }
}

fn receiver(c: Circuit, port: NortonPortId, h: f64) -> Result<AnalogSolverBridge> {
    let mut b = AnalogSolverBridge::new(Simulator::new(c, config(h), vec![], true)?, 1., 8)?;
    b.bind_norton_port_with_mode(0, SLOT, port, driver(), NortonPublicationMode::DriveOnly)?;
    assert!(b.open(SvTick(0))?.is_empty());
    Ok(b)
}

fn samples(b: &mut AnalogSolverBridge, from: f64, until: f64) -> Result<Vec<(f64, f64)>> {
    let mut values = Vec::new();
    let mut at = PhysTime::from_sec(from, 1.)?;
    let stop = PhysTime::from_sec(until, 1.)?;
    loop {
        match b.certify(at, stop, 1, &[0])? {
            Certification::Pending => continue,
            Certification::Clear(_) => return Ok(values),
            Certification::Earliest(batch) => {
                for e in batch {
                    at = e.at;
                    let AmsValue::Norton { g, j } = e.drive.value else {
                        unreachable!()
                    };
                    values.push((at.diff_sec(PhysTime(0), 1.), j / g));
                }
            }
        }
    }
}

#[test]
fn moving_common_mode_has_no_crossings_and_joins_components() -> Result<()> {
    let mut c = CircuitBuilder::new();
    let pad = c.node("pad");
    let reference = c.node("ref");
    for n in [pad, reference] {
        c.voltage(n, GROUND, Source::Pwl(vec![(0., -2.), (1., 4.), (2., -2.)]));
    }
    let port = c.norton_port(pad, 1., 0.1, 0.)?;
    c.set_norton_observer(port, reference, vec![-1., 0., 1.], Both, Some(0.))?;
    let c = c.build()?;
    assert_eq!(c.connected_components(&[])?.components.len(), 1);
    let mut b = receiver(c, port, 1.)?;
    assert!(samples(&mut b, 0., 3.)?.is_empty());
    Ok(())
}

#[test]
fn one_step_double_crossing_tangent_and_signed_slope() -> Result<()> {
    // q = 4u(1-u), h=2 seconds. q=.75 at t=.5 and 1.5. Its slope
    // crosses -0.5 V/s at t=1.25, where q=.9375. q=1 is a tangency.
    for (direction, times) in [
        (Both, vec![0.5, 1.25, 1.5]),
        (Rise, vec![0.5, 1.25]),
        (Fall, vec![1.25, 1.5]),
    ] {
        let mut c = CircuitBuilder::new();
        let n = c.node("pad");
        c.resistor(n, GROUND, 1.);
        c.smooth_current(GROUND, n, |t| (t * (2. - t), 2. - 2. * t));
        let port = c.norton_port(n, 1., f64::MAX, 0.)?;
        c.set_norton_observer(port, GROUND, vec![0.75, 1.], direction, Some(-0.5))?;
        let mut b = receiver(c.build()?, port, 2.)?;
        let values = samples(&mut b, 0., 2.)?;
        assert_eq!(values.len(), times.len(), "{values:?}");
        for ((t, q), expected) in values.into_iter().zip(times) {
            assert!((t - expected).abs() < 1e-13 && (q - t * (2. - t)).abs() < 1e-13);
        }
        assert_eq!(b.simulator().stats.accepted, 1);
    }
    Ok(())
}

#[test]
fn differential_rc_level_and_slope_match_exponential_decay() -> Result<()> {
    // C starts at 1 V relative to the fixed reference. tau=RC=2 s,
    // giving q=exp(-t/2), dq/dt=-q/2.
    let mut c = CircuitBuilder::new();
    let n = c.node("pad");
    let r = c.node("ref");
    c.voltage(r, GROUND, Source::Dc(2.));
    c.capacitor(n, r, 1.);
    c.resistor(n, r, 2.);
    c.ic(n, 3.);
    c.ic(r, 2.);
    let port = c.norton_port(n, 1., f64::MAX, 0.)?;
    c.set_norton_observer(port, r, vec![0.75], Both, Some(-0.25))?;
    let sim = Simulator::new(c.build()?, config(0.01), vec![], false)?;
    let mut b = AnalogSolverBridge::new(sim, 1., 8)?;
    b.bind_norton_port_with_mode(0, SLOT, port, driver(), NortonPublicationMode::DriveOnly)?;
    let values = samples(&mut b, 0., 2.)?;
    assert_eq!(values.len(), 2, "{values:?}");
    for ((t, q), expected) in values.into_iter().zip([0.75_f64, 0.5]) {
        assert!((t + 2. * expected.ln()).abs() < 1e-5, "{t} {q}");
        assert!((q - expected).abs() < 1e-5);
    }
    Ok(())
}

#[test]
fn coincident_levels_coalesce_and_explicit_events_preserve_deadband() -> Result<()> {
    let mut c = CircuitBuilder::new();
    let n = c.node("pad");
    c.voltage(n, GROUND, Source::Pwl(vec![(0., 0.), (4., 4.)]));
    let port = c.norton_port(n, 1., 1., 0.)?;
    c.set_norton_observer(port, GROUND, vec![0.5, 1., 2.5], Both, None)?;
    let mut b = receiver(c.build()?, port, 1.)?;
    assert_eq!(
        samples(&mut b, 0., 3.5)?,
        [(0.5, 0.5), (1., 1.), (2., 2.), (2.5, 2.5), (3., 3.)]
    );
    Ok(())
}

#[test]
fn level_corner_touch_and_slope_corner_survive_checkpoint() -> Result<()> {
    let build = || -> Result<_> {
        let mut c = CircuitBuilder::new();
        let n = c.node("n");
        c.voltage(n, GROUND, Source::Pwl(vec![(0., 0.), (2., 2.), (4., 0.)]));
        let port = c.norton_port(n, 1., f64::MAX, 0.)?;
        c.set_norton_observer(port, GROUND, vec![1., 2.], Both, Some(0.))?;
        receiver(c.build()?, port, 1.)
    };
    let mut b = build()?;
    assert_eq!(samples(&mut b, 0., 1.5)?, [(1., 1.)]);
    b.seal(SvTick(1), PhysTime::at(SvTick(1)))?;
    let image = b.checkpoint()?;
    let mut resumed = build()?;
    resumed.restore_checkpoint(&image)?;
    for bridge in [&mut b, &mut resumed] {
        assert_eq!(samples(bridge, 1., 4.)?, [(2., 2.), (3., 1.)]);
    }
    assert_eq!(b.event_hash(), resumed.event_hash());
    Ok(())
}

#[test]
fn settled_jump_coalesces_levels_and_keeps_ground_referenced_current() -> Result<()> {
    let mut c = CircuitBuilder::new();
    let n = c.node("n");
    let r = c.node("ref");
    c.voltage(r, GROUND, Source::Dc(2.));
    c.resistor(n, GROUND, 1.);
    let port = c.norton_port(n, 1., f64::MAX, 0.)?;
    c.set_norton_observer(port, r, vec![-1., 0., 1.], Rise, Some(0.))?;
    let mut b = receiver(c.build()?, port, 1.)?;
    for _ in 0..2 {
        let events = b.settle(PhysTime(0), 1, &[change(1., 6.)])?;
        assert_eq!(events.len(), 1);
        assert_eq!(b.norton_port_readback(0, SLOT)?, Some((1., -3.)));
        assert!(b.settle(PhysTime(0), 1, &[change(0., 0.)])?.is_empty());
    }
    assert!(samples(&mut b, 0., 1.)?.is_empty());
    Ok(())
}

#[test]
fn rejects_invalid_observers_and_any_slope_on_a_noise_clock() -> Result<()> {
    let mut c = CircuitBuilder::new();
    let n = c.node("pad");
    c.resistor(n, GROUND, 1.);
    let port = c.norton_port(n, 1., 0.1, 0.)?;
    for levels in [
        vec![1., 0.],
        vec![0., -0.],
        vec![f64::INFINITY],
        vec![f64::NAN],
    ] {
        assert!(c
            .set_norton_observer(port, GROUND, levels, Both, None)
            .is_err());
    }
    assert!(c
        .set_norton_observer(port, Node(85), vec![], Both, None)
        .is_err());
    assert!(c
        .set_norton_observer(port, GROUND, vec![], Both, Some(f64::NAN))
        .is_err());
    c.set_norton_observer(port, GROUND, vec![], Both, Some(-1.))?;
    let c = c.build()?;
    for seed in [None, Some(42)] {
        let cfg = Config {
            noise_fmax: Some(1.),
            white_noise_seed: seed,
            ..config(1.)
        };
        let err = Simulator::new(c.clone(), cfg, vec![], true).err().unwrap();
        assert!(err.to_string().contains("noise_fmax"));
    }
    let mut s = Simulator::new(c, config(1.), vec![], true)?;
    s.config.noise_fmax = Some(1.);
    assert!(s.step(1.).is_err());
    assert!(AnalogSolverBridge::new(s, 1., 8).is_err());
    Ok(())
}

#[test]
fn slope_plateau_and_unequal_one_sided_derivatives() -> Result<()> {
    let mut c = CircuitBuilder::new();
    let n = c.node("pad");
    c.resistor(n, GROUND, 1.);
    // At the ordinary mesh endpoint t=1, a level arrives on the incoming
    // step and a slope crossing is established by the next step.
    c.smooth_current(GROUND, n, |t| {
        if t <= 1. {
            (t, 1.)
        } else {
            (1. + 2. * (t - 1.), 2.)
        }
    });
    let port = c.norton_port(n, 1., f64::MAX, 0.)?;
    c.set_norton_observer(port, GROUND, vec![1.], Both, Some(1.5))?;
    let mut b = receiver(c.build()?, port, 1.)?;
    assert_eq!(samples(&mut b, 0., 3.)?, [(1., 1.)]);

    let mut c = CircuitBuilder::new();
    let n = c.node("pad");
    c.voltage(
        n,
        GROUND,
        Source::Pwl(vec![(0., 0.), (1., 1.), (3., 1.), (4., 0.)]),
    );
    let port = c.norton_port(n, 1., f64::MAX, 0.)?;
    c.set_norton_observer(port, GROUND, vec![], Both, Some(0.))?;
    let mut b = receiver(c.build()?, port, 1.)?;
    assert_eq!(samples(&mut b, 0., 4.)?, [(3., 1.)]);
    Ok(())
}

#[test]
fn binding_after_initial_drive_uses_the_settled_band() -> Result<()> {
    let mut c = CircuitBuilder::new();
    let n = c.node("pad");
    c.resistor(n, GROUND, 1.);
    let port = c.norton_port(n, 1., f64::MAX, 0.)?;
    c.set_norton_observer(port, GROUND, vec![1.], Both, None)?;
    let mut sim = Simulator::new(c.build()?, config(1.), vec![], true)?;
    sim.set_norton_drive(port, 0., 2.)?;
    let mut b = AnalogSolverBridge::new(sim, 1., 8)?;
    b.bind_norton_port_with_mode(0, SLOT, port, driver(), NortonPublicationMode::DriveOnly)?;
    assert!(samples(&mut b, 0., 1.)?.is_empty());
    Ok(())
}
