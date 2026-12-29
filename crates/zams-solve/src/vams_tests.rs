use super::*;
use crate::{
    api::{AmsDriverHandle, AmsSignalId},
    cross, CircuitBuilder, Config, DenseStep, Method, Simulator, Source, Threshold, GROUND,
};

#[test]
fn timer_ticks_are_epoch_relative_even_on_replay() {
    let start = 7.1e-12;
    let period = 13.7e-12;
    let timer = Trigger::Timer {
        start,
        period: Some(period),
    };
    let mut t = 0.;
    for k in 0..10000 {
        let tick = start + f64::from(k) * period;
        assert_eq!(timer.next_tick(t), Some(tick));
        assert_eq!(timer.next_tick(tick.next_down()), Some(tick));
        t = tick;
    }
    let once = Trigger::Timer {
        start,
        period: None,
    };
    assert_eq!(once.next_tick(0.), Some(start));
    assert_eq!(once.next_tick(start), None);
}

fn guard(node: Node, level: f64, kind: EventKind) -> crate::SsE2l {
    cross(
        node,
        Threshold::Absolute {
            low: level,
            high: level,
        },
        0,
        0,
        AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 0,
        },
    )
    .vams_event(kind, 0.)
    .unwrap()
}

#[test]
fn exact_endpoint_arms_the_return_edge_before_feedback() -> Result<()> {
    for (kind, start) in [(EventKind::Rising, -1.), (EventKind::Falling, 1.)] {
        let step = DenseStep {
            start: 0.,
            end: 1.,
            middle: 0.5,
            first: vec![start].into(),
            stage: vec![start * 0.5],
            last: vec![0.].into(),
            method: Method::Trapezoidal,
        };
        let mut g = guard(Node(0), 0., kind);
        g.initialize(&step.first);
        let initial = g.state();
        let edges = g.observe(&step)?;
        assert_eq!(edges.len(), 1);
        assert_eq!(edges[0].time, step.end);
        // The instantaneous reversal is filtered by direction, but must
        // put the guard back on the starting side of the next crossing.
        assert!(g.jump(step.end, &step.first).is_none());
        assert_eq!(g.state(), initial);
    }
    Ok(())
}

#[test]
fn secant_isolates_both_directions_in_one_step() {
    let step = DenseStep {
        start: 0.,
        end: 1.,
        middle: 0.5,
        first: vec![0.].into(),
        stage: vec![1.],
        last: vec![0.].into(),
        method: Method::Trapezoidal,
    };
    for (kind, expected) in [
        (EventKind::Rising, vec![0.25]),
        (EventKind::Above, vec![0.25]),
        (EventKind::Falling, vec![0.75]),
        (EventKind::Either, vec![0.25, 0.75]),
    ] {
        let mut g = guard(Node(0), 0.75, kind);
        g.initialize(&step.first);
        let events = g.observe(&step).unwrap();
        assert_eq!(events.len(), expected.len());
        for (e, t) in events.iter().zip(expected) {
            assert!((e.time - t).abs() < 1e-14);
        }
    }
    let mut touch = guard(Node(0), 1., EventKind::Either);
    touch.initialize(&step.first);
    assert!(touch.observe(&step).unwrap().is_empty());
}

#[test]
fn transition_distinguishes_signed_zero_targets() -> Result<()> {
    let mut tr = Transition::new(Node(0), 0., 0., 2., 2.);
    assert!(tr.drive(0., -0., 0.01, true, None)?);
    assert_eq!(tr.value(0.).to_bits(), (-0.0_f64).to_bits());
    for (time, target) in [(1., 0.), (3., -0.)] {
        assert!(tr.drive(time, target, 0.01, false, None)?);
        assert!(!tr.drive(time, target, 0.01, false, None)?);
        assert_eq!(tr.value(time).to_bits(), (-target).to_bits());
        assert_eq!(tr.value(time + 2.).to_bits(), target.to_bits());
    }
    Ok(())
}

#[test]
fn delayed_transition_preserves_negative_zero_at_interior_knots_and_holds() -> Result<()> {
    let mut tr = Transition::new(Node(0), -0., 10., 2., 2.);
    tr.drive(0., 1., 0.01, false, None)?;
    tr.drive(2., -0., 0.01, false, None)?;
    tr.drive(6., 1., 0.01, false, None)?;
    assert_eq!(tr.value(12.), 1.);
    for t in [0., 5., 10., 14., 15., 16.] {
        assert_eq!(tr.value(t).to_bits(), (-0.0_f64).to_bits(), "t={t}");
    }
    Ok(())
}

#[test]
fn delayed_reversal_preserves_the_queued_pulse() -> Result<()> {
    let mut tr = Transition::new(Node(0), 0., 10., 4., 8.);
    tr.drive(1., 1., 0.01, false, None)?;
    tr.drive(3., 0., 0.01, false, None)?;
    assert_eq!(tr.next_break(3.), Some(11.));
    assert_eq!(tr.value(12.), 0.25);
    assert_eq!(tr.value(13.), 0.5);
    assert_eq!(tr.slope(13.), -0.125);
    assert_eq!(tr.next_break(13.), Some(17.));
    assert_eq!(tr.value(17.), 0.);
    assert_eq!(tr.value(21.), 0.);
    Ok(())
}

#[test]
fn same_time_reversal_survives_cancellation_and_checkpoint() -> Result<()> {
    use crate::disk_io::{Decoder, Encoder};
    let fresh = || Transition::new(Node(0), -0., 3., 8., 4.);
    let mut tr = fresh();
    tr.drive(0., 4., 0.01, false, None)?;
    tr.drive(2., 1., 0.01, false, None)?;
    assert_eq!(tr.next_break(5.), None);
    let mut bytes = Encoder(Vec::new());
    tr.encode(&mut bytes)?;
    let mut restored = fresh();
    restored.decode(&mut Decoder(&bytes.0))?;
    assert_eq!(
        restored.interrupted.unwrap().origin.to_bits(),
        (-0.0_f64).to_bits()
    );
    restored.drive(2., 0., 0.01, false, None)?;
    assert_eq!(restored.next_break(5.), Some(6.));
    restored.drive(2.5, 8., 0.01, false, None)?;
    assert_eq!(restored.value(5.5), 0.5);
    assert_eq!(restored.slope(5.5), 1.);
    Ok(())
}

#[test]
fn successive_retargets_preserve_the_full_swing_until_completion() -> Result<()> {
    let mut tr = Transition::new(Node(0), 0., 0., 8., 4.);
    tr.drive(0., 4., 0.01, false, None)?;
    tr.drive(2., 8., 0.01, false, None)?;
    assert_eq!(tr.value(2.), 1.);
    assert_eq!(tr.slope(2.), 1.);
    tr.drive(3., 16., 0.01, false, None)?;
    assert_eq!(tr.value(3.), 2.);
    assert_eq!(tr.slope(3.), 2.);
    tr.drive(4., 0., 0.01, false, None)?;
    assert_eq!(tr.value(4.), 4.);
    assert_eq!(tr.slope(4.), -4.);
    tr.drive(4.5, 8., 0.01, false, None)?;
    assert_eq!(tr.value(4.5), 2.);
    assert_eq!(tr.slope(4.5), 1.);
    assert_eq!(tr.next_break(4.5), Some(10.5));
    tr.drive(10.5, 12., 0.01, false, None)?;
    assert_eq!(tr.next_break(10.5), Some(18.5));
    Ok(())
}

#[test]
fn interrupting_at_the_current_level_cancels_the_ramp() -> Result<()> {
    let mut tr = Transition::new(Node(0), 0., 0., 4., 8.);
    tr.drive(0., 1., 0.01, false, None)?;
    tr.drive(2., 0.5, 0.01, false, None)?;
    assert_eq!(tr.next_break(2.), None);
    assert_eq!(tr.value(3.), 0.5);
    tr.drive(3., -0., 0.01, false, None)?;
    assert_eq!(tr.next_break(3.), Some(11.));
    assert_eq!(tr.value(11.).to_bits(), (-0.0_f64).to_bits());
    Ok(())
}

#[test]
fn edge_on_outgoing_pwl_segment_drives_once() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let vin = b.node("in");
    let out = b.node("out");
    // Touch at 1, return below, then pass through zero at a corner at 3.
    b.voltage(
        vin,
        GROUND,
        Source::Pwl(vec![(0., -1.), (1., 0.), (2., -1.), (3., 0.), (5., 0.5)]),
    );
    let id = b.transition_voltage(out, GROUND, 0., 0., 0.25, 0.5)?;
    let held = b.node("held");
    let sampled = b.transition_voltage(held, GROUND, -1., 0., 0.25, 0.5)?;
    let mut g = guard(vin, 0., EventKind::Rising);
    g.drive_transition(id, 1.)?;
    g.drive_transition_sampled_at(sampled, vin, GROUND, None)?;
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            initial_step: 2.,
            max_step: 2.,
            adaptive: false,
            ..Config::default()
        },
        vec![g],
        true,
    )?;
    assert!(sim.advance(3.)?.is_empty());
    let mark = sim.snapshot()?;
    for _ in 0..2 {
        let events = sim.advance(3.125)?;
        assert_eq!(events.len(), 1);
        assert_eq!(events[0].time, 3.);
        assert_eq!(sim.voltage(out), 0.5);
        assert_eq!(sim.voltage(held), -0.5);
        sim.restore(&mark)?;
    }
    Ok(())
}

#[test]
fn above_at_dc_and_equal_threshold() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let out = b.node("out");
    b.voltage(input, GROUND, Source::Dc(1.));
    let id = b.transition_voltage(out, GROUND, 0., 0.5, 0.25, 1.)?;
    let mut high = guard(input, 0.5, EventKind::Above);
    high.drive_transition(id, 2.)?;
    let mut sim = Simulator::new(
        b.build()?,
        Config::default(),
        vec![high, guard(input, 1., EventKind::Above)],
        true,
    )?;
    assert_eq!(sim.voltage(out), 2.);
    assert_eq!(sim.initial_events().count(), 1);
    assert!(sim.advance(1e-10)?.is_empty());
    Ok(())
}

#[test]
fn sampled_transition_uses_dc_and_right_limit_jump_voltages() -> Result<()> {
    let build = |reverse| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [p, n, out] = ["p", "n", "out"].map(|name| b.node(name));
        b.voltage(n, GROUND, Source::Dc(0.25));
        b.resistor(p, n, 1.);
        let port = b.norton_port_between(p, n, None, 1., 0.)?;
        let id = b.transition_voltage(out, GROUND, -1., 0.5, 0.25, 0.25)?;
        let mut above = guard(n, 0., EventKind::Above);
        above.drive_transition_sampled_at(id, GROUND, n, None)?;
        let mut edge = guard(p, 0.5, EventKind::Rising);
        let (p, n) = if reverse { (n, p) } else { (p, n) };
        edge.drive_transition_sampled_at(id, p, n, None)?;
        let sim = Simulator::new(
            b.build()?,
            Config {
                adaptive: false,
                initial_step: 0.25,
                max_step: 0.25,
                ..Default::default()
            },
            vec![above, edge],
            true,
        )?;
        Ok((sim, port, out))
    };
    let (mut sim, port, out) = build(false)?;
    assert_eq!(sim.voltage(out), -0.25);
    sim.advance(0.25)?;
    assert_eq!(sim.set_norton_drive(port, 0., 1.)?.len(), 1);
    sim.advance(0.5)?;
    // The input moves again during the delay, without another rising edge.
    assert!(sim.set_norton_drive(port, 0., 2.)?.is_empty());
    sim.advance(1.)?;
    assert_eq!(sim.voltage(out), 1.);

    let original = crate::AnalogSolverBridge::new(build(false)?.0, 1., 2)?;
    let mut reversed = crate::AnalogSolverBridge::new(build(true)?.0, 1., 2)?;
    assert!(reversed
        .restore_checkpoint(&original.checkpoint()?)
        .is_err());
    Ok(())
}
