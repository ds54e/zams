use zams_solve::{api::*, *};

const TICK: f64 = 1e-12;
const G: f64 = 1e-3;
const C: f64 = 10e-12;
const SLOT: u32 = 3;

fn change(g: f64, j: f64) -> BoundaryChange {
    BoundaryChange {
        slot: SLOT,
        value: AmsValue::norton(g, j),
        strength: vec![],
        forced_bits: vec![],
    }
}
fn driver() -> AmsDriverHandle {
    AmsDriverHandle {
        net: AmsSignalId(3),
        ordinal: 1,
    }
}

#[test]
fn dc_drive_biases_mos_gate_before_the_first_publication() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let dd = b.node("dd");
    let gate = b.node("gate");
    let out = b.node("out");
    b.voltage(dd, GROUND, Source::Dc(1.2));
    b.mos1(Mos1::new(MosType::Nmos, out, gate, GROUND, GROUND));
    b.mos1(Mos1::new(MosType::Pmos, out, gate, dd, dd));
    let input = b.norton_port(gate, None, f64::MAX, 0.)?;
    let output = b.norton_port(out, None, 0.1, 0.)?;
    let circuit = b.build()?;
    for drive in [
        DcDrive::Thevenin {
            dc_v: 1.2,
            dc_r_ohm: 1000.,
        },
        DcDrive::Norton {
            dc_g: G,
            dc_j: 1.2 / 1000.,
        },
    ] {
        let mut c = circuit.clone();
        AnalogSolverBridge::register_dc_drive(&mut c, input, drive)?;
        let sim = Simulator::new(c, Config::default(), vec![], true)?;
        assert!((sim.voltage(gate) - 1.2).abs() < 1e-10);
        let low = sim.voltage(out);
        assert!(low.abs() < 0.01);

        let mut bridge = AnalogSolverBridge::new(sim, TICK, 4)?;
        bridge.bind_norton_port_with_mode(
            0,
            SLOT,
            input,
            driver(),
            NortonPublicationMode::DriveOnly,
        )?;
        bridge.bind_norton_port(
            0,
            SLOT + 1,
            output,
            AmsDriverHandle {
                net: AmsSignalId(4),
                ordinal: 0,
            },
        )?;
        let events = bridge.open(SvTick(0))?;
        assert_eq!(events.len(), 1);
        assert_eq!(events[0].slot, SLOT + 1);
        assert_eq!(bridge.norton_port_readback(0, SLOT + 1)?, Some((low, 0.)));
        assert_eq!(bridge.metrics().d2a_changes, 0);
    }
    Ok(())
}

#[test]
fn dc_stamps_share_a_node_and_settle_replaces_only_the_edited_port() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("pad");
    b.resistor(n, GROUND, 1000.);
    let voltage = b.norton_port(n, None, 0.1, 0.)?;
    let current = b.norton_port(n, None, 0.1, 0.)?;
    let mut c = b.build()?;
    AnalogSolverBridge::register_dc_drive(
        &mut c,
        voltage,
        DcDrive::Thevenin {
            dc_v: -3.,
            dc_r_ohm: 1000.,
        },
    )?;
    AnalogSolverBridge::register_dc_drive(&mut c, current, DcDrive::Norton { dc_g: 0., dc_j: G })?;
    let sim = Simulator::new(c, Config::default(), vec![], true)?;
    let mut bridge = AnalogSolverBridge::new(sim, TICK, 4)?;
    bridge.bind_norton_port(0, SLOT, voltage, driver())?;
    bridge.open(SvTick(0))?;
    let (v, i) = bridge.norton_port_readback(0, SLOT)?.unwrap();
    assert!((v + 1.).abs() < 1e-12 && (i - 2. * G).abs() < 1e-15);
    bridge.settle(PhysTime(0), 1, &[change(0., 0.)])?;
    assert!((bridge.simulator().voltage(n) - 1.).abs() < 1e-12);
    Ok(())
}

#[test]
fn invalid_dc_registrations_preserve_the_previous_stamp() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("pad");
    b.resistor(n, GROUND, 1000.);
    let port = b.norton_port(n, None, 0.1, 0.)?;
    let mut c = b.build()?;
    let valid = DcDrive::Norton {
        dc_g: G,
        dc_j: -2. * G,
    };
    AnalogSolverBridge::register_dc_drive(&mut c, port, valid)?;
    let mut register = |drive| AnalogSolverBridge::register_dc_drive(&mut c, port, drive);
    for r in [-1., 0., -0., f64::NAN, f64::INFINITY, f64::from_bits(1)] {
        assert!(register(DcDrive::Thevenin {
            dc_v: 0.,
            dc_r_ohm: r
        })
        .is_err());
    }
    assert!(register(DcDrive::Thevenin {
        dc_v: f64::MAX,
        dc_r_ohm: 0.5
    })
    .is_err());
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(register(DcDrive::Thevenin {
            dc_v: value,
            dc_r_ohm: 1.
        })
        .is_err());
        assert!(register(DcDrive::Norton {
            dc_g: value,
            dc_j: 0.
        })
        .is_err());
        assert!(register(DcDrive::Norton {
            dc_g: 0.,
            dc_j: value
        })
        .is_err());
    }
    assert!(register(DcDrive::Norton {
        dc_g: -1.,
        dc_j: 0.
    })
    .is_err());

    let mut empty = CircuitBuilder::new().build()?;
    assert!(AnalogSolverBridge::register_dc_drive(&mut empty, port, valid).is_err());
    let sim = Simulator::new(c, Config::default(), vec![], true)?;
    assert!((sim.voltage(n) + 1.).abs() < 1e-12);
    Ok(())
}

#[test]
fn explicit_dc_release_matches_unregistered_checkpoint_bytes() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("pad");
    b.resistor(n, GROUND, 1000.);
    b.current(GROUND, n, Source::Dc(G));
    let port = b.norton_port(n, None, 0.1, 0.)?;
    let unset = b.build()?;
    let mut released = unset.clone();
    AnalogSolverBridge::register_dc_drive(
        &mut released,
        port,
        DcDrive::Norton {
            dc_g: -0.,
            dc_j: -0.,
        },
    )?;
    let initial = |c| -> Result<_> {
        let sim = Simulator::new(c, Config::default(), vec![], true)?;
        let mut bridge = AnalogSolverBridge::new(sim, TICK, 4)?;
        bridge.bind_norton_port(0, SLOT, port, driver())?;
        let events = bridge.open(SvTick(0))?;
        assert_eq!(events.len(), 1);
        Ok((event_log_hash(&events), bridge.checkpoint()?))
    };
    let (hash, bytes) = initial(unset)?;
    let (released_hash, released_bytes) = initial(released)?;
    assert_eq!(hash, released_hash);
    assert_eq!(bytes.as_bytes(), released_bytes.as_bytes());
    Ok(())
}

fn rc(step: f64, delta: f64, method: Method) -> Result<(Simulator, Node, NortonPortId)> {
    let mut b = CircuitBuilder::new();
    let n = b.node("pad");
    b.resistor(n, GROUND, 1. / G);
    b.capacitor(n, GROUND, C);
    let id = b.norton_port(n, DEFAULT_NORTON_G_PUB, delta, 0.)?;
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            initial_step: step,
            max_step: step,
            adaptive: false,
            method,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.current_probes.push(CurrentProbe::new(n, GROUND, G));
    Ok((sim, n, id))
}
fn bridge(h: f64, delta: f64, depth: usize) -> Result<(AnalogSolverBridge, Node, NortonPortId)> {
    let (sim, n, id) = rc(h, delta, Method::TrBdf2)?;
    let mut b = AnalogSolverBridge::new(sim, TICK, 5)?;
    b.bind_norton_port(0, SLOT, id, driver())?;
    b.set_speculation_depth(depth);
    Ok((b, n, id))
}
/// Resolve in a fixed order, using only the external driver's contribution as feedback to MS.
fn resolve(event: &AmsBoundaryEvent, external: (f64, f64)) -> f64 {
    let AmsValue::Norton { g, j } = event.drive.value else {
        panic!("expected Norton drive")
    };
    assert_eq!(g, DEFAULT_NORTON_G_PUB);
    (external.1 + j) / (external.0 + g)
}
fn exact(t: f64) -> f64 {
    -0.5 * (-t / 5e-9).exp_m1()
}

struct Run {
    events: Vec<(f64, f64)>,
    max_error: f64,
    q: f64,
}
fn exchange(h: f64, delta: f64) -> Result<Run> {
    let (mut b, n, id) = bridge(h, delta, 64)?;
    let initial = b.open(SvTick(0))?;
    assert_eq!(initial.len(), 1);
    assert_eq!(resolve(&initial[0], (0., 0.)), 0.);
    let ext = (G, G);
    let response = b.settle(PhysTime(0), 1, &[change(ext.0, ext.1)])?;
    let mut held = resolve(&response[0], ext);
    assert_eq!(held, 0.);
    let stop = PhysTime::at(SvTick(30_000));
    let mut events = vec![];
    let mut phi = PhysTime(0);
    let mut max_error = 0_f64;
    loop {
        match b.certify(phi, stop, 1, &[0])? {
            Certification::Pending => continue,
            Certification::Clear(_) => break,
            Certification::Earliest(batch) => {
                for e in batch {
                    assert!(e.at > phi);
                    phi = e.at;
                    let t = phi.diff_sec(PhysTime(0), TICK);
                    max_error = max_error.max((held - exact(t)).abs());
                    held = resolve(&e, ext);
                    assert!((held - exact(t)).abs() < 1e-6, "t={t:e}, v={held}");
                    events.push((t, held));
                }
            }
        }
    }
    b.seal(SvTick(30_000), stop)?;
    let t = stop.diff_sec(PhysTime(0), TICK);
    max_error = max_error.max((held - exact(t)).abs());
    assert!(max_error <= delta + 1e-6, "{max_error:e}");
    let q = b.norton_port_charge(0, id)?;
    let resistor_charge = G * (0.5 * t - 5e-9 * exact(t));
    assert!((q + C * b.voltage_at(stop, n)? + resistor_charge).abs() < 3e-18);
    let sim = b.simulator();
    assert!(
        (sim.norton_port_charge(id) + C * sim.voltage(n) + sim.current_probes[0].charge).abs()
            < 1e-22
    );
    Ok(Run {
        events,
        max_error,
        q,
    })
}
#[test]
fn rc_divider_dense_exchange_is_mesh_independent_and_first_order_in_deadband() -> Result<()> {
    let full = exchange(20e-12, 0.015)?;
    let half = exchange(10e-12, 0.015)?;
    assert_eq!(full.events.len(), half.events.len());
    for ((ta, va), (tb, vb)) in full.events.iter().zip(&half.events) {
        assert!((ta - tb).abs() < 3e-14 && (va - vb).abs() < 1e-12);
    }
    assert!((full.q - half.q).abs() < 3e-18);
    let tighter = exchange(20e-12, 0.0075)?;
    assert!((full.max_error / tighter.max_error - 2.).abs() < 1e-3);
    Ok(())
}
#[test]
fn ledger_uses_each_accepted_methods_quadrature() -> Result<()> {
    for method in [
        Method::BackwardEuler,
        Method::Trapezoidal,
        Method::SpiceTrap,
        Method::TrBdf2,
    ] {
        let (mut sim, n, id) = rc(0.6e-9, 0.01, method)?;
        sim.set_norton_drive(id, G, G)?;
        sim.advance(3.03e-9)?;
        let v = sim.voltage(n);
        let q = sim.norton_port_charge(id);
        assert!(
            (C * v + q + sim.current_probes[0].charge).abs() < 1e-24,
            "{method:?}"
        );
        sim.set_norton_drive(id, G, -G)?;
        assert!((sim.voltage(n) - v).abs() <= f64::EPSILON * v.abs());
        assert_eq!(sim.norton_port_charge(id), q);
    }
    Ok(())
}
#[test]
fn invalid_drives_are_atomic_and_loop_cap_counts_settles_per_time() -> Result<()> {
    let (mut b, _, _) = bridge(TICK, 0.1, 8)?;
    let mut initial = b.open(SvTick(0))?;
    let hash = event_log_hash(&initial);
    initial[0].drive.value = AmsValue::Norton { g: G, j: -0. };
    assert_eq!(event_log_hash(&initial), hash);
    for (g, j) in [
        (-1., 0.),
        (f64::NAN, 0.),
        (f64::INFINITY, 0.),
        (0., f64::NEG_INFINITY),
        (0., f64::NAN),
    ] {
        assert!(b.settle(PhysTime(0), 1, &[change(g, j)]).is_err());
        assert_eq!(b.event_hash(), hash);
    }
    for second in [change(G, G), change(G, -G)] {
        let metrics = b.metrics();
        assert_eq!(
            b.settle(PhysTime(0), 2, &[change(G, G), second])
                .unwrap_err(),
            AmsError::ProtocolViolation("duplicate Norton port slot in settle batch".into())
        );
        assert_eq!(b.metrics(), metrics);
        assert_eq!(b.event_hash(), hash);
        assert_eq!(b.norton_port_readback(0, SLOT)?, Some((0., 0.)));
    }
    for round in 0..8 {
        let j = G * (round + 1) as f64;
        let response = b.settle(PhysTime(0), 1, &[change(G, j)])?;
        assert_eq!(response.len(), 1);
        assert_eq!(resolve(&response[0], (G, j)), 0.);
    }
    b.seal(SvTick(0), PhysTime(0))?;
    b.invalidate(2, &[SLOT])?;
    assert_eq!(
        b.settle(PhysTime(0), 2, &[change(G, G)]).unwrap_err(),
        AmsError::ProtocolViolation(
            "RNM-LOOP: Norton boundary exceeded 8 zero-delay iterations".into()
        )
    );
    assert_eq!(
        b.settle(PhysTime::at(SvTick(1)), 2, &[change(G, G)])?.len(),
        1
    );
    Ok(())
}
#[test]
fn speculation_replays_norton_edits_and_sealed_observations_bit_exactly() -> Result<()> {
    fn run(depth: usize) -> Result<(u64, u64, u64, u64)> {
        let (mut b, n, id) = bridge(100e-12, 0.009, depth)?;
        b.open(SvTick(0))?;
        b.settle(PhysTime(0), 1, &[change(G, G)])?;
        let mut phi = PhysTime(0);
        for (k, generation, j) in [(1507, 2, 0.), (4229, 3, G), (6901, 4, 0.)] {
            let limit = PhysTime::at(SvTick(k));
            loop {
                // Allow speculative negotiation to pass the next external breakpoint.
                let _ = b.negotiate(Some(SvTick(k + 3000)), generation - 1)?;
                match b.certify(phi, limit, generation - 1, &[0])? {
                    Certification::Pending => (),
                    Certification::Earliest(e) => phi = e[0].at,
                    Certification::Clear(_) => break,
                }
            }
            b.open(SvTick(k))?;
            b.invalidate(generation, &[SLOT])?;
            b.settle(limit, generation, &[change(G, j)])?;
            b.seal(SvTick(k), limit)?;
            phi = limit;
        }
        assert!(b.metrics().rollback_count > 0);
        Ok((
            b.event_hash(),
            b.committed_trajectory_hash(),
            b.voltage_at(phi, n)?.to_bits(),
            b.norton_port_charge(0, id)?.to_bits(),
        ))
    }
    let reference = run(1)?;
    assert_eq!(run(8)?, reference);
    assert_eq!(run(64)?, reference);
    Ok(())
}

#[test]
fn two_ports_conserve_charge_across_swapped_drives_and_rollback() -> Result<()> {
    // Both ports drive the same RC node. Swapping which port drives 1 V keeps
    // the voltage trajectory but exchanges the two signed current ledgers.
    #[derive(Debug, PartialEq)]
    struct Run {
        event_hash: u64,
        trajectory: u64,
        v: f64,
        q_high: f64,
        q_low: f64,
    }
    fn run(high: usize, reverse_batch: bool, speculate: bool) -> Result<Run> {
        let mut c = CircuitBuilder::new();
        let n = c.node("shared");
        c.resistor(n, GROUND, 1. / G);
        c.capacitor(n, GROUND, C);
        let ports = [
            c.norton_port(n, None, 1., 0.)?,
            c.norton_port(n, None, 1., 0.)?,
        ];
        let config = Config {
            initial_step: 20. * TICK,
            max_step: 20. * TICK,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.build()?, config, vec![], true)?;
        sim.current_probes.push(CurrentProbe::new(n, GROUND, G));
        let mut b = AnalogSolverBridge::new(sim, TICK, 4)?;
        for (k, &port) in ports.iter().enumerate() {
            let slot = SLOT + k as u32;
            let handle = AmsDriverHandle {
                net: AmsSignalId(slot as usize),
                ordinal: 1,
            };
            b.bind_norton_port(0, slot, port, handle)?;
        }
        let changes = |active: usize| {
            let mut batch = [change(G, 0.), change(G, 0.)];
            batch[1].slot += 1;
            batch[active].value = AmsValue::norton(G, G);
            if reverse_batch {
                batch.reverse();
            }
            batch
        };
        b.open(SvTick(0))?;
        b.settle(PhysTime(0), 1, &changes(1 - high))?;
        if speculate {
            assert!(matches!(
                b.negotiate(Some(SvTick(3000)), 1)?,
                Certification::Clear(_)
            ));
        }
        let flip = SvTick(53);
        b.open(flip)?;
        let rollbacks = b.metrics().rollback_count;
        b.invalidate(2, &[SLOT, SLOT + 1])?;
        if speculate {
            assert!(b.metrics().rollback_count > rollbacks);
        }
        let at = PhysTime::at(flip);
        let response = b.settle(at, 2, &changes(high))?;
        assert_eq!(response.len(), 2);
        let v = b.simulator().voltage(n);
        let mut sum_i = 0.;
        for k in 0..2 {
            let (v_pub, i_pub) = b.norton_port_readback(0, SLOT + k as u32)?.unwrap();
            let j = if k == high { G } else { 0. };
            assert_eq!(v_pub.to_bits(), v.to_bits());
            assert_eq!(i_pub.to_bits(), (G * v - j).to_bits());
            sum_i += i_pub;
        }
        assert!((sum_i + G * v + b.simulator().accepted_qdot()[n.0]).abs() < 1e-15);

        let end = SvTick(2047);
        let at = PhysTime::at(end);
        b.open(end)?;
        b.settle(at, 2, &changes(high))?;
        b.seal(end, at)?;
        let v = b.voltage_at(at, n)?;
        let q_high = b.norton_port_charge(0, ports[high])?;
        let q_low = b.norton_port_charge(0, ports[1 - high])?;
        let resistor_q = b.simulator().current_probes[0].charge;
        assert!((q_high + q_low + C * v + resistor_q).abs() < 1e-24);
        let expected_difference = -G * (end.0 - 2 * flip.0) as f64 * TICK;
        assert!((q_high - q_low - expected_difference).abs() < 1e-24);
        Ok(Run {
            event_hash: b.event_hash(),
            trajectory: b.committed_trajectory_hash(),
            v,
            q_high,
            q_low,
        })
    }
    let mut swapped = vec![];
    for high in 0..2 {
        let reference = run(high, false, false)?;
        assert_eq!(run(high, true, false)?, reference);
        assert_eq!(run(high, false, true)?, reference);
        assert_eq!(run(high, true, true)?, reference);
        swapped.push(reference);
    }
    assert!((swapped[0].v - swapped[1].v).abs() < 1e-14);
    assert!((swapped[0].q_high - swapped[1].q_high).abs() < 1e-24);
    assert!((swapped[0].q_low - swapped[1].q_low).abs() < 1e-24);
    Ok(())
}
#[test]
fn unbounded_search_checks_norton_deadband() -> Result<()> {
    let (mut b, _, _) = bridge(1e-9, 0.02, 8)?;
    b.open(SvTick(0))?;
    assert!(matches!(b.negotiate(None, 0)?, Certification::Clear(_)));
    b.settle(PhysTime(0), 1, &[change(G, G)])?;
    assert!(matches!(b.negotiate(None, 1)?, Certification::Earliest(_)));
    Ok(())
}

#[test]
fn drive_only_edits_skip_forced_wakeups_and_still_count_rounds() -> Result<()> {
    let (sim, _, id) = rc(100. * TICK, 0.02, Method::TrBdf2)?;
    let mut b = AnalogSolverBridge::new(sim, TICK, 5)?;
    b.bind_norton_port_with_mode(0, SLOT, id, driver(), NortonPublicationMode::DriveOnly)?;
    assert!(b.open(SvTick(0))?.is_empty());
    // The RC voltage is continuous. Both a changed and a repeated drive stay in-band.
    for _ in 0..8 {
        assert!(b.settle(PhysTime(0), 1, &[change(G, G)])?.is_empty());
    }
    assert!(matches!(
        b.negotiate(Some(SvTick(2)), 1)?,
        Certification::Clear(_)
    ));
    assert_eq!(b.norton_port_readback(0, SLOT)?, None);
    let err = b.settle(PhysTime(0), 1, &[change(G, -G)]).unwrap_err();
    assert_eq!(
        err,
        AmsError::ProtocolViolation(
            "RNM-LOOP: Norton boundary exceeded 8 zero-delay iterations".into()
        )
    );
    assert_eq!(b.metrics().d2a_changes, 8);
    let stop = PhysTime::at(SvTick(1000));
    let Certification::Earliest(batch) = b.certify(PhysTime(0), stop, 1, &[0])? else {
        panic!("missing RC deadband crossing")
    };
    assert!(batch[0].at > PhysTime::at(SvTick(1)));
    let (v, i) = b.norton_port_readback(0, SLOT)?.unwrap();
    assert!((v - 0.02).abs() < 1e-14);
    assert_eq!(i.to_bits(), (G * v - G).to_bits());
    Ok(())
}

#[test]
fn readback_preserves_voltage_and_current_bits_lost_in_wire_equivalent() -> Result<()> {
    let mut c = CircuitBuilder::new();
    let n = c.node("bias");
    c.voltage(n, GROUND, Source::Dc(0.123));
    let id = c.norton_port(n, None, 0.1, 0.)?;
    let sim = Simulator::new(c.build()?, Config::default(), vec![], true)?;
    let initial = sim.voltage(n);
    let mut b = AnalogSolverBridge::new(sim, TICK, 5)?;
    b.bind_norton_port(0, SLOT, id, driver())?;
    assert_eq!(b.norton_port_readback(0, SLOT)?, None);
    let batch = b.open(SvTick(0))?;
    let (v, i) = b.norton_port_readback(0, SLOT)?.unwrap();
    assert_ne!(resolve(&batch[0], (0., 0.)).to_bits(), initial.to_bits());
    assert_eq!((v.to_bits(), i.to_bits()), (initial.to_bits(), 0));

    // The external current is smaller than half an ULP of g_pub * v.
    let j = 1e-22;
    let batch = b.settle(PhysTime(0), 1, &[change(0., j)])?;
    let (v, i) = b.norton_port_readback(0, SLOT)?.unwrap();
    assert_eq!(v.to_bits(), b.simulator().voltage(n).to_bits());
    assert_eq!(i.to_bits(), (-j).to_bits());
    assert_eq!(batch[0].drive.value, AmsValue::norton(G, G * v));
    Ok(())
}

#[test]
fn nonlinear_cutset_jump_preserves_voltage_difference_and_terminal_charge() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let n = b.node("n");
    b.ic(a, 1.);
    b.nonlinear_capacitor(NonlinearCapacitor::new(a, n, 2e-12, 1e-12));
    b.resistor(n, GROUND, 1.);
    let id = b.norton_port(a, 2.5, 0.01, 0.1)?;
    let sim = Simulator::new(b.build()?, Config::default(), vec![], false)?;
    let old = sim.accepted_charge().to_vec();
    let mut bridge = AnalogSolverBridge::new(sim, TICK, 8)?;
    bridge.bind_norton_port(0, SLOT, id, driver())?;
    let initial = bridge.open(SvTick(0))?;
    assert_eq!(initial[0].drive.value, AmsValue::norton(2.5, 2.5));
    let batch = bridge.settle(PhysTime(0), 1, &[change(1., 0.)])?;
    let sim = bridge.simulator();
    assert!((sim.voltage(a) - 0.5).abs() < 1e-12 && (sim.voltage(n) + 0.5).abs() < 1e-12);
    let AmsValue::Norton { g, j } = batch[0].drive.value else {
        panic!()
    };
    assert_eq!(g, 2.5);
    assert!((j / (g + 1.) - sim.voltage(a)).abs() < 1e-15);
    assert!(sim
        .accepted_charge()
        .iter()
        .zip(old)
        .all(|(v, old)| (v - old).abs() < 1e-24));
    assert!((sim.accepted_qdot()[a.0] + 0.5).abs() < 1e-12);
    assert_eq!(sim.norton_port_charge(id), 0.);
    Ok(())
}

#[test]
fn dense_relative_guard_finds_outward_and_return_crossings_in_one_step() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("v");
    b.resistor(n, GROUND, 1.);
    b.smooth_current(GROUND, n, |t| (1. + 4. * t * (1. - t), 4. - 8. * t));
    let id = b.norton_port(n, None, 0., 0.25)?;
    let sim = Simulator::new(
        b.build()?,
        Config {
            initial_step: 1.,
            max_step: 1.,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let mut bridge = AnalogSolverBridge::new(sim, 1., 8)?;
    bridge.bind_norton_port(0, SLOT, id, driver())?;
    let initial = bridge.open(SvTick(0))?;
    assert_eq!(resolve(&initial[0], (0., 0.)), 1.);
    // One speculative step contains all five crossings. Only deliveries advance readback.
    assert!(matches!(
        bridge.negotiate(Some(SvTick(2)), 0)?,
        Certification::Earliest(_)
    ));
    assert_eq!(bridge.norton_port_readback(0, SLOT)?, Some((1., 0.)));
    let mut phi = PhysTime(0);
    let mut values = vec![];
    while let Certification::Earliest(batch) =
        bridge.certify(phi, PhysTime::at(SvTick(1)), 0, &[0])?
    {
        for e in batch {
            assert!(e.at > phi);
            phi = e.at;
            let t = phi.diff_sec(PhysTime(0), 1.);
            let v = resolve(&e, (0., 0.));
            assert!((v - (1. + 4. * t * (1. - t))).abs() < 1e-14);
            let (sample, i) = bridge.norton_port_readback(e.part, e.slot)?.unwrap();
            assert_eq!(e.drive.value, AmsValue::norton(G, G * sample));
            assert_eq!(i.to_bits(), 0);
            values.push(v);
        }
    }
    let expected = [1.25, 1.5625, 1.953125, 1.46484375, 1.0986328125];
    assert_eq!(values.len(), expected.len());
    assert!(values
        .into_iter()
        .zip(expected)
        .all(|(v, w)| (v - w).abs() < 1e-14));
    assert_eq!(bridge.simulator().stats.accepted, 1);
    Ok(())
}

#[test]
fn builder_rejects_invalid_boundary_nodes_conductance_and_tolerances() {
    let mut b = CircuitBuilder::new();
    let n = b.node("v");
    for (node, g, abs, rel) in [
        (GROUND, G, 1., 1.),
        (Node(84), G, 0., 0.),
        (n, 0., 0., 0.),
        (n, f64::NAN, 0., 0.),
        (n, f64::INFINITY, 0., 0.),
        (n, G, -0.01, 0.),
        (n, G, 0., -1.),
        (n, G, f64::NAN, 0.),
        (n, G, 0., f64::INFINITY),
    ] {
        assert!(b.norton_port(node, g, abs, rel).is_err());
    }
}

#[test]
fn zero_deadband_is_rejected_at_registration() {
    let mut b = CircuitBuilder::new();
    let n = b.node("v");
    let error = b.norton_port(n, None, 0., 0.).unwrap_err();
    assert!(error.to_string().contains("deadband"));
}

#[test]
fn dense_norton_publication_limit_rolls_back_the_failed_step() -> Result<()> {
    let (mut b, _, _) = bridge(1e-9, 1e-12, 1)?;
    b.open(SvTick(0))?;
    b.settle(PhysTime(0), 1, &[change(G, G)])?;
    b.seal(SvTick(0), PhysTime(0))?;
    let image = b.checkpoint()?;
    for _ in 0..2 {
        let err = b.open(SvTick(1000)).unwrap_err();
        assert!(
            err.to_string().contains("dense Norton publication limit"),
            "{err}"
        );
        assert_eq!(b.simulator().time, 0.);
        assert_eq!(b.checkpoint()?.as_bytes(), image.as_bytes());
    }
    Ok(())
}

#[test]
fn instantaneous_norton_checkpoint_retains_legacy_bytes() -> Result<()> {
    let (mut b, _, _) = bridge(128. * TICK, 1., 4)?;
    b.open(SvTick(0))?;
    b.settle(PhysTime(0), 1, &[change(G, G)])?;
    let cut = PhysTime::at(SvTick(64));
    b.open(SvTick(64))?;
    b.seal(SvTick(64), cut)?;
    let image = b.checkpoint()?;
    // Pin the complete SOLVPOL2 image. This interior cut still has a
    // time-zero anchor, so also check the variant without UICSTART.
    assert_eq!(
        (image.as_bytes().len(), fnv1a(FNV_OFFSET, image.as_bytes())),
        (932, 0xc3b0_5e5e_7162_ebbc)
    );
    let mut bytes = image.as_bytes().to_vec();
    let disk = bytes.windows(8).position(|w| w == b"ZAMSCKP\0").unwrap();
    let tag = bytes.windows(9).position(|w| w == b"UICSTART\0").unwrap();
    bytes.drain(tag..tag + 9);
    let size = &mut bytes[disk - 8..disk];
    let len = u64::from_le_bytes(size.try_into().unwrap()) - 9;
    size.copy_from_slice(&len.to_le_bytes());
    for range in [disk..disk + len as usize, 0..bytes.len()] {
        let (body, checksum) = bytes[range].split_last_chunk_mut::<8>().unwrap();
        *checksum = fnv1a(FNV_OFFSET, body).to_le_bytes();
    }
    assert_eq!(
        (bytes.len(), fnv1a(FNV_OFFSET, &bytes)),
        (923, 0x74a7_e9b9_dfa1_4dd5)
    );
    // Both restores replay the dense successor and count that replay.
    b.restore_checkpoint(&image)?;
    let restored = b.checkpoint()?;
    b.restore_checkpoint(&BridgeCheckpoint::read_from(bytes.as_slice())?)?;
    assert_eq!(b.checkpoint()?.as_bytes(), restored.as_bytes());
    Ok(())
}

fn ramped_divider(transition: f64) -> Result<(Simulator, Node, NortonPortId)> {
    let mut b = CircuitBuilder::new();
    let node = b.node("loaded");
    b.resistor(node, GROUND, 1.);
    let port = b.norton_port_with_ramp(node, None, 0.125, 0., transition)?;
    let mut circuit = b.build()?;
    AnalogSolverBridge::register_dc_drive(
        &mut circuit,
        port,
        DcDrive::Norton { dc_g: 3., dc_j: 8. },
    )?;
    let sim = Simulator::new(
        circuit,
        Config {
            method: Method::TrBdf2,
            initial_step: 4.,
            max_step: 4.,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    Ok((sim, node, port))
}

#[test]
fn preempted_norton_divider_resumes_from_instantaneous_stamp() -> Result<()> {
    for bad in [-1., f64::NAN, f64::INFINITY] {
        assert!(ramped_divider(bad).is_err());
    }
    let (mut sim, node, port) = ramped_divider(8.)?;
    assert_eq!(sim.voltage(node), 2.);
    sim.set_norton_drive(port, 1., -4.)?;
    assert_eq!(sim.voltage(node), 2.);
    let (step, _) = sim.step(2.)?;
    let divider = |s: f64| (8. - 12. * s) / (4. - 2. * s);
    assert!(
        (step.node_at(node, step.middle) - divider(step.time_at(step.middle) / 8.)).abs() < 1e-14
    );
    let cut = sim.voltage(node);
    assert!((cut - divider(0.25)).abs() < 1e-14);
    let mark = sim.snapshot()?;
    sim.set_norton_drive(port, 2.5, 5.)?;
    assert_eq!(sim.circuit.next_break(2_f64.next_down()), Some(2.));
    assert_eq!(sim.circuit.next_break(2.), None);
    sim.restore(&mark)?;
    sim.set_norton_drive(port, 1., -4.)?;
    assert_eq!(sim.circuit.next_break(2.), Some(8.));
    sim.set_norton_drive(port, 0., 0.)?;
    assert_eq!(sim.voltage(node), cut);
    assert_eq!(sim.circuit.next_break(2.), Some(10.));
    // Release from (2.5 S, 5 A), including both the shunt and injected current.
    sim.advance(6.)?;
    assert!((sim.voltage(node) - 2.5 / 2.25).abs() < 1e-14);
    let cp = sim.checkpoint(&[])?;
    let mut worker = sim.worker_clone(&cp)?;
    sim.advance(12.)?;
    worker.advance(12.)?;
    assert_eq!(sim.voltage(node), 0.);
    assert_eq!(sim.circuit.next_break(12.), None);
    assert_eq!(
        worker.norton_port_charge(port).to_bits(),
        sim.norton_port_charge(port).to_bits()
    );
    assert_eq!(worker.trajectory_hash, sim.trajectory_hash);
    sim.restore(&mark)?;
    assert_eq!(sim.circuit.next_break(2.), Some(8.));
    sim.advance(8.)?;
    assert_eq!(sim.voltage(node), -2.);
    Ok(())
}

#[test]
fn clipped_charge_integrates_the_endpoint_current_chord() -> Result<()> {
    for method in [
        Method::Trapezoidal,
        Method::SpiceTrap,
        Method::Gear2,
        Method::TrBdf2,
    ] {
        let mut c = CircuitBuilder::new();
        let pad = c.node("pad");
        c.resistor(pad, GROUND, 1.);
        let port = c.norton_port_with_ramp(pad, None, f64::MAX, 0., 2.)?;
        let cfg = Config {
            method,
            adaptive: false,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.build()?, cfg, vec![], true)?;
        sim.set_norton_drive(port, 0., 2.)?; // j(t) = t through t = 2.
        let mut b = AnalogSolverBridge::new(sim, 1., 4)?;
        b.seal(SvTick(1), PhysTime::at(SvTick(1)))?;
        let initial = b.norton_port_charge(0, port)?;
        for (t, expected) in [(1.5, -0.625), (1.75, -1.03125), (2., -1.5)] {
            let at = PhysTime::from_sec(t, 1.)?;
            b.seal(at.tick_rn()?, at)?;
            assert_eq!(
                b.norton_port_charge(0, port)? - initial,
                expected,
                "{method:?} at {t}"
            );
        }
    }
    Ok(())
}

#[test]
fn positive_quadratic_norton_current_has_increasing_sealed_charge() -> Result<()> {
    for method in [Method::Trapezoidal, Method::TrBdf2] {
        let mut c = CircuitBuilder::new();
        let pad = c.node("pad");
        c.voltage(pad, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
        let port = c.norton_port_with_ramp(pad, None, f64::MAX, 0., 1.)?;
        let cfg = Config {
            method,
            adaptive: false,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.build()?, cfg, vec![], true)?;
        sim.set_norton_drive(port, 1., 0.)?; // g(t) Vpad(t) = t².
        let mut b = AnalogSolverBridge::new(sim, 1., 4)?;
        let mut previous = 0.;
        for t in [0.25, 0.5, GAMMA, 0.75, 1_f64.next_down(), 1.] {
            let at = PhysTime::from_sec(t, 1.)?;
            b.seal(at.tick_rn()?, at)?;
            let q = b.norton_port_charge(0, port)?;
            assert!(
                q > 0. && q >= previous,
                "{method:?} at {t}: {q} after {previous}"
            );
            previous = q;
            let expected = match method {
                Method::Trapezoidal => 0.5 * t * t,
                Method::TrBdf2 if t <= GAMMA => 0.5 * GAMMA * t * t,
                Method::TrBdf2 if t >= 1_f64.next_down() => {
                    let w = 1. / (2. * (2. - GAMMA));
                    w * GAMMA.powi(2) + (1. - 2. * w)
                }
                _ => continue,
            };
            assert!(
                (q - expected).abs() < 1e-15,
                "{method:?} at {t}: {q} vs {expected}"
            );
        }
    }
    Ok(())
}

#[test]
fn ramp_charge_uses_each_methods_stage_currents() -> Result<()> {
    for method in [
        Method::BackwardEuler,
        Method::Trapezoidal,
        Method::SpiceTrap,
        Method::Gear2,
        Method::TrBdf2,
    ] {
        let mut b = CircuitBuilder::new();
        let n = b.node("clamped");
        b.voltage(n, GROUND, Source::Pwl(vec![(0., 1.), (2., 3.)]));
        let port = b.norton_port_with_ramp(n, None, 1., 0., 2.)?;
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method,
                adaptive: false,
                initial_step: 1.,
                max_step: 1.,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.set_norton_drive(port, 4., 2.)?;
        // V(t) = 1+t, g(t) = 2t, j(t) = t. Current is t + 2t².
        let i = |t: f64| t + 2. * t * t;
        let mut expected = 0.;
        while sim.time < 2. {
            let (s, _) = sim.step(2.)?;
            let h = s.end - s.start;
            expected += h * match s.method {
                Method::BackwardEuler => i(s.end),
                Method::TrBdf2 => {
                    let w = 1. / (2. * (2. - s.middle));
                    w * (i(s.start) + i(s.time_at(s.middle))) + (1. - 2. * w) * i(s.end)
                }
                _ => 0.5 * (i(s.start) + i(s.end)),
            };
            assert!(
                (sim.norton_port_charge(port) - expected).abs() < 1e-14,
                "{method:?}"
            );
        }
    }
    Ok(())
}

#[test]
fn legacy_deadband_words_and_checkpoint() -> Result<()> {
    let (mut b, _, _) = bridge(0.2e-9, 0.125, 4)?;
    let mut batch = b.open(SvTick(0))?;
    batch.extend(b.settle(PhysTime(0), 1, &[change(G, G)])?);
    let end = PhysTime::at(SvTick(12_000));
    let mut phi = PhysTime(0);
    loop {
        match b.certify(phi, end, 1, &[0])? {
            Certification::Clear(_) => break,
            Certification::Pending => continue,
            Certification::Earliest(events) => {
                phi = events[0].at;
                batch.extend(events);
            }
        }
    }
    b.seal(SvTick(12_000), end)?;
    let words: Vec<_> = batch
        .iter()
        .map(|e| {
            let AmsValue::Norton { j, .. } = e.drive.value else {
                unreachable!()
            };
            format!("{:016x}", j.to_bits())
        })
        .collect();
    let checkpoint = fnv1a(FNV_OFFSET, b.checkpoint()?.as_bytes());
    // Captured from the original ground-referenced deadband implementation.
    assert_eq!(
        words,
        [
            "0000000000000000",
            "bf50624dd2f1a9fc",
            "bf489374bc6a7efa",
            "bf40624dd2f1a9fc",
            "bf30624dd2f1a9fc"
        ]
    );
    // SOLVPOL2 changes the image, preserving every event and published word.
    assert_eq!(checkpoint, 0xa5e6_df50_71e9_5659);
    assert_eq!(event_log_hash(&batch), 0x716472487cc1cf2c);
    Ok(())
}

#[path = "../norton_port/observer.rs"]
mod observer;

#[path = "../norton_port/floating.rs"]
mod floating;
