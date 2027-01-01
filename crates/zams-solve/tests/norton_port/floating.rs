use super::*;
use zams_solve::linear::Backend;

const GROUNDED_ZAMSBRCKP1: &[u8; 802] = b"\
    \x5a\x41\x4d\x53\x42\x52\x43\x4b\x50\x31\x2d\x10\x46\x2e\x50\xc7\xea\xc7\x00\x00\
    \x00\x00\x00\x00\x00\x00\x04\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x86\x65\x81\x43\x6b\xa6\xb2\x80\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x01\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x01\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x03\x00\
    \x00\x00\x00\x00\x00\x00\x00\x01\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x04\x00\x00\x00\x00\x00\x00\x00\x17\xba\xd2\x3b\x4c\xa6\xe8\xc5\xf5\
    \x01\x00\x00\x00\x00\x00\x00ZAMSCKP\0\x53\x28\xe2\x9c\x06\
    \xa8\xce\x87\xa3\x7c\x4f\x60\xaa\xed\xa3\xc5\x01\x00\x00\x00\x00\x00\x00\x00\xd3\
    \x94\x6d\xd0\x88\x85\xfa\xac\x00\x00\x00\x00\x00\x00\xf0\x3f\x00\x00\x00\x00\x00\
    \x00\x00\xf0\x7f\x04\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x0c\x40\
    \x00\x00\x00\x00\x00\x00\x08\x40\x00\x00\x00\x00\x00\x00\xe0\xbf\x00\x00\x00\x00\
    \x00\x00\xe0\xbf\x04\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x80\
    \x00\x00\x00\x00\x00\x00\x00\x80\x00\x00\x00\x00\x00\x00\x00\x80\x00\x00\x00\x00\
    \x00\x00\x00\x80\x04\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x80\
    \x00\x00\x00\x00\x00\x00\x00\x80\x00\x00\x00\x00\x00\x00\x00\x80\x00\x00\x00\x00\
    \x00\x00\x00\x80\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\xe0\x3f\x00\x00\x00\x00\x00\x00\xf0\x3f\x04\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x02\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\xe0\x3f\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x59\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\xd0\x3f\x00\
    \x00\x00\x00\x00\x00\xc0\xbf\x00\x00\x00\x00\x00\x00\xe0\x3f\x00\x00\x00\x00\x00\
    \x00\xe0\x3f\x7a\xe7\xcf\xcc\x13\xd4\xce\x3f\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x04\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x2b\x5b\x13\xe1\xf7\x1f\x13\xf6\x00\x00\x00\x00\x00\x00\x00\x00\x00\x01\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x03\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x04\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x04\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\xf0\
    \x3f\x01\x00\x00\x00\x00\x00\x00\xe0\x3f\x00\x00\x00\x00\x00\x00\xe0\x3f\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x4e\x52\x54\x52\x41\x4d\x50\x31\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\
    \x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x4c\x27\xf1\x87\x4d\xf9\
    \x80\xcc\
";

fn config() -> Config {
    Config {
        method: Method::TrBdf2,
        initial_step: 0.5,
        max_step: 0.5,
        adaptive: false,
        ..Default::default()
    }
}

#[test]
fn preempted_floating_drive_has_sub_femtoamp_ground_leakage_over_ten_volts() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("pad");
    let n = b.node("return");
    // The common-mode clamp is the only connection to ground. Its branch
    // unknown measures leakage independently of the port's charge ledger.
    let ground_current = b.voltage(n, GROUND, Source::Pwl(vec![(0., -5.), (5., 5.)]));
    let load_current = b.voltage(p, n, Source::Dc(0.75));
    let id = b.norton_port_between_with_ramp(p, n, None, 1., 0., 4.)?;
    let mut sim = Simulator::new(b.build()?, config(), vec![], true)?;
    assert_eq!(sim.voltage(n), -5.);
    sim.set_norton_drive(id, 0.004, 0.006)?;
    let mut leakage_bound = 0_f64;
    let mut charge = 0.;
    let current = |t: f64| {
        let (g, j) = if t <= 1. {
            (0.001 * t, 0.0015 * t)
        } else {
            // Preempt at (0.001 S, 0.0015 A) and finish four seconds later.
            (0.001 + 0.001 * (t - 1.), 0.0015 - 0.001 * (t - 1.))
        };
        g * 0.75 - j
    };
    while sim.time < 5. {
        if sim.time == 1. {
            sim.set_norton_drive(id, 0.005, -0.0025)?;
        }
        let (s, _) = sim.step(5.)?;
        for u in [0., s.middle, 1.] {
            let t = s.time_at(u);
            assert!((s.node_at(n, u) - (2. * t - 5.)).abs() < 2e-14);
            assert!((s.node_at(load_current, u) + current(t)).abs() < 1e-16);
        }
        // |a| + |b| + |c| bounds the entire dense polynomial on [0,1].
        let i = Quadratic::through(
            s.first[ground_current.0],
            s.stage[ground_current.0],
            s.last[ground_current.0],
            s.middle,
        );
        let bound = i.a.abs() + i.b.abs() + i.c.abs();
        assert!(bound < 1e-15, "{bound:e} A on [{}, {}]", s.start, s.end);
        leakage_bound = leakage_bound.max(bound);
        charge += 0.5 * (s.end - s.start) * (current(s.start) + current(s.end));
        assert!((sim.norton_port_charge(id) - charge).abs() < 1e-16);
    }
    assert_eq!(sim.voltage(n), 5.);
    eprintln!("10 V common-mode swing: maximum dense ground-current bound {leakage_bound:e} A");
    let c = sim.conservation_stats;
    assert_eq!(c.intervals, 4 * sim.stats.accepted);
    for r in [c.r_v, c.r_i, c.r_q, c.r_e] {
        assert!(r < 1e-15, "{c:?}");
    }
    Ok(())
}

#[test]
fn released_port_connects_both_terminals_and_the_observer() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("pad");
    let n = b.node("return");
    let r = b.node("sense");
    let other = b.node("other");
    for terminal in [p, n, r, other] {
        b.resistor(terminal, GROUND, 1000.);
    }
    let id = b.norton_port_between(p, n, None, 1., 0.)?;
    b.set_norton_observer(id, r, vec![], NortonDirection::Both, None)?;
    let c = b.build()?;
    assert_eq!(
        c.connected_components(&[])?.components,
        [vec![p, n, r], vec![other]]
    );
    // Each load is 1 kOhm. A 1 mS shunt and a 3 mA injection give
    // +1 V and -1 V at the two terminals, hence a signed current of -1 mA.
    let mut s = Simulator::new(c, config(), vec![], true)?;
    s.set_norton_drive(id, G, 3. * G)?;
    assert!((s.voltage(p) - 1.).abs() < 1e-15 && (s.voltage(n) + 1.).abs() < 1e-15);
    let mut bridge = AnalogSolverBridge::new(s, 1., 4)?;
    bridge.bind_norton_port(0, SLOT, id, driver())?;
    bridge.open(SvTick(0))?;
    let (sense, current) = bridge.norton_port_readback(0, SLOT)?.unwrap();
    assert!((sense - 1.).abs() < 1e-15 && (current + G).abs() < 1e-17);
    let at = PhysTime::from_sec(0.25, 1.)?;
    bridge.seal(at.tick_rn()?, at)?;
    assert!((bridge.norton_port_charge(0, id)? + 0.25 * G).abs() < 1e-17);
    Ok(())
}

#[test]
fn rejects_invalid_returns_and_ideal_rail_shorts() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    let short = b.node("wire");
    let branch = b.voltage(n, short, Source::Dc(0.));
    for ret in [p, branch, Node(99)] {
        assert!(b.norton_port_between(p, ret, None, 1., 0.).is_err());
    }
    b.norton_port_between(p, n, None, 1., 0.)?;
    // Complete the short after port registration.
    b.voltage(short, p, Source::Dc(0.));
    assert!(b.build().unwrap_err().to_string().contains("shorted"));

    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.resistor(p, GROUND, 1.);
    b.resistor(n, GROUND, 1.);
    b.norton_port_between(p, n, None, 1., 0.)?;
    let mut c = b.build()?;
    let x = c.dc(0., &Backend::Auto)?;
    assert!(c
        .close_contact_at_jump(0., p, n, &x, &Backend::Auto)
        .is_err());
    assert_eq!(c.dc(0., &Backend::Auto)?, x);
    Ok(())
}

#[test]
fn checkpoint_distinguishes_the_return_and_preserves_explicit_ground_bytes() -> Result<()> {
    let build = |return_name: Option<&str>| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let n = b.node("n");
        b.voltage(n, GROUND, Source::Dc(3.));
        b.voltage(p, n, Source::Pwl(vec![(0., 0.), (2., 1.)]));
        let port = match return_name {
            Some(name) => {
                let ret = b.node(name);
                b.norton_port_between_with_ramp(p, ret, None, 0.25, 0., 2.)?
            }
            None => b.norton_port_with_ramp(p, None, 0.25, 0., 2.)?,
        };
        // Same sense pins on every bridge. Only the electrical return differs.
        b.set_norton_observer(port, n, vec![], NortonDirection::Both, None)?;
        let mut sim = Simulator::new(b.build()?, config(), vec![], true)?;
        sim.set_norton_drive(port, 0.25, -0.125)?;
        let policy = sim.circuit.resolved_policy(&sim.config)?;
        let mut b = AnalogSolverBridge::new(sim, 0.25, 4)?;
        b.bind_norton_port(0, SLOT, port, driver())?;
        Ok((b, port, policy))
    };
    let (mut legacy, id, policy) = build(None)?;
    let (mut grounded, _, _) = build(Some("gnd"))?;
    let (mut floating, _, _) = build(Some("n"))?;
    for tick in 0..=4 {
        let tick = SvTick(tick);
        let at = PhysTime::at(tick);
        assert_eq!(legacy.open(tick)?, grounded.open(tick)?);
        let events = floating.open(tick)?;
        if !events.is_empty() {
            let (v, i) = floating.norton_port_readback(0, SLOT)?.unwrap();
            let t = 0.25 * tick.0 as f64;
            assert!((v - 0.5 * t).abs() < 1e-14);
            assert!((i - (t * t + t) / 16.).abs() < 1e-14);
        }
        for b in [&mut legacy, &mut grounded, &mut floating] {
            b.seal(tick, at)?;
        }
        assert_eq!(
            legacy.norton_port_charge(0, id)?.to_bits(),
            grounded.norton_port_charge(0, id)?.to_bits()
        );
        assert_eq!(
            legacy.checkpoint()?.as_bytes(),
            grounded.checkpoint()?.as_bytes()
        );
    }
    let image = floating.checkpoint()?;
    let before = grounded.checkpoint()?;
    // Keep the entire tick-4 fixture. Only the nested image length, policy
    // key, SOLVPOL2 record and two checksums change at the cutover.
    let mut expected = GROUNDED_ZAMSBRCKP1.to_vec();
    let record = zams_api::encode_solvpol2(&policy).unwrap();
    assert_eq!(record.len(), 153);
    expected[139..147].copy_from_slice(&662_u64.to_le_bytes());
    expected[163..171].copy_from_slice(&0x95e4_b976_e322_3d1a_u64.to_le_bytes());
    expected.splice(543..543, 153_u64.to_le_bytes().into_iter().chain(record));
    expected[801..809].copy_from_slice(&0x1327_ad00_291c_5fe5_u64.to_le_bytes());
    expected[955..963].copy_from_slice(&0x4db4_0b56_41a7_62b5_u64.to_le_bytes());
    assert_eq!(before.as_bytes(), expected);
    let (v, i) = grounded.norton_port_readback(0, SLOT)?.unwrap();
    assert_eq!(
        (v.to_bits(), i.to_bits()),
        (0.5_f64.to_bits(), 0.5_f64.to_bits())
    );
    assert_eq!(
        grounded.norton_port_charge(0, id)?.to_bits(),
        0x3fce_d413_cccf_e77a
    );
    assert!(grounded.restore_checkpoint(&image).is_err());
    assert_eq!(grounded.checkpoint()?.as_bytes(), before.as_bytes());

    let (mut replay, _, _) = build(Some("n"))?;
    replay.restore_checkpoint(&BridgeCheckpoint::read_from(image.as_bytes())?)?;
    for tick in 5..=8 {
        let tick = SvTick(tick);
        assert_eq!(floating.open(tick)?, replay.open(tick)?);
        for b in [&mut floating, &mut replay] {
            b.seal(tick, PhysTime::at(tick))?;
        }
        assert_eq!(
            floating.checkpoint()?.as_bytes(),
            replay.checkpoint()?.as_bytes()
        );
    }
    Ok(())
}

fn ramped_buffer(return_voltage: Option<f64>) -> Result<(Simulator, NortonPortId, Node, Node)> {
    let mut b = CircuitBuilder::new();
    let p = b.node("pad");
    let n = if let Some(v) = return_voltage {
        let n = b.node("return");
        b.voltage(n, GROUND, Source::Dc(v));
        n
    } else {
        GROUND
    };
    let out = b.node("buffer");
    b.resistor(p, n, 1.);
    let id = b.norton_port_between_with_ramp(p, n, None, 1., 0., 4.)?;
    let current = b.vcvs(out, GROUND, p, n, 1.);
    b.capacitor(out, GROUND, 1.);
    Ok((
        Simulator::new(b.build()?, config(), vec![], true)?,
        id,
        out,
        current,
    ))
}

#[test]
fn jump_during_a_ramp_recovers_the_differentiated_load_current() -> Result<()> {
    for return_voltage in [None, Some(0.), Some(2.)] {
        let (mut sim, id, out, current) = ramped_buffer(return_voltage)?;
        sim.set_norton_drive(id, 1., 2.)?;
        sim.advance(2.)?;
        sim.jump()?;
        // Vout = j/(1+g) = 2t/(4+t), so the buffer supplies 8/(4+t)^2 A.
        assert!((sim.voltage(out) - 2. / 3.).abs() < 1e-14);
        assert!((sim.voltage(current) + 2. / 9.).abs() < 1e-14);
    }
    Ok(())
}

#[test]
fn ramp_corners_update_buffer_current_and_preserve_charge() -> Result<()> {
    let (mut sim, id, out, current) = ramped_buffer(None)?;
    sim.set_norton_drive(id, 1., 2.)?;
    assert_eq!(sim.voltage(current), -0.5);
    assert_eq!(sim.accepted_charge()[out.0], 0.);
    sim.advance(2.)?;
    let charge = sim.accepted_charge()[out.0];
    let ledger = sim.norton_port_charge(id);
    // Hold g at 0.5 S and reverse dj/dt to -0.375 A/s. The 1 F load
    // discharges at 0.25 V/s from its mid-ramp voltage of 2/3 V.
    sim.set_norton_drive(id, 0.5, -0.5)?;
    assert!((sim.voltage(current) - 0.25).abs() < 1e-14);
    assert!((sim.accepted_charge()[out.0] - charge).abs() < 1e-14);
    assert_eq!(sim.norton_port_charge(id), ledger);
    sim.advance(5.5)?;
    let (incoming, _) = sim.step(7.)?;
    assert_eq!(sim.time, 6.);
    assert!((incoming.last[current.0] - 0.25).abs() < 1e-14);
    assert!(sim.voltage(current).abs() < 1e-14);
    assert!((sim.accepted_charge()[out.0] + 1. / 3.).abs() < 1e-14);
    assert_eq!(sim.step(7.)?.0.first[current.0], 0.);
    Ok(())
}

#[test]
fn bridge_settle_exposes_right_limit_buffer_current_at_ramp_start() -> Result<()> {
    let (sim, id, out, current) = ramped_buffer(Some(0.))?;
    let mut b = AnalogSolverBridge::new(sim, 1., 4)?;
    b.bind_norton_port(0, SLOT, id, driver())?;
    b.open(SvTick(0))?;
    b.settle(PhysTime(0), 1, &[change(1., 2.)])?;
    assert_eq!(b.simulator().voltage(current), -0.5);
    assert_eq!(b.simulator().accepted_charge()[out.0], 0.);
    Ok(())
}
