use zams_solve::{api::*, *};

const EPOCH: u64 = (1 << 55) + 1;
const RC_SLOT: u32 = 3;

fn tick(k: u64) -> SvTick {
    SvTick(EPOCH + k)
}
fn driver(slot: u32) -> AmsDriverHandle {
    AmsDriverHandle {
        net: AmsSignalId(slot as usize),
        ordinal: 1,
    }
}
fn change(slot: u32, value: AmsValue) -> BoundaryChange {
    BoundaryChange {
        slot,
        value,
        strength: vec![],
        forced_bits: vec![],
    }
}

fn fixture(
    method: Method,
    workers: usize,
    rc: f64,
) -> Result<(AnalogSolverBridge, Node, NortonPortId)> {
    let cfg = Config {
        method,
        initial_step: 0.137,
        max_step: 0.31,
        adaptive: true,
        osdi_workers: workers,
        rtol: 1e-4,
        ..Config::default()
    };
    let mut c = CircuitBuilder::new();
    let pad = c.node("pad");
    let dd = c.node("vdd");
    c.voltage(dd, GROUND, Source::Dc(1.));
    c.capacitor(pad, GROUND, 0.02);
    let mut d = SsL2e::new(dd, pad, GROUND, 50., Coupling::Pin4);
    d.transition = 2.3;
    c.l2e(d);
    let mut guard = SsE2l::new(
        pad,
        Threshold::Absolute {
            low: 0.35,
            high: 0.65,
        },
        0,
        1,
        driver(1),
    );
    guard.tx = 0.13;
    let sim = Simulator::new(c.build()?, cfg.clone(), vec![guard], false)?;
    let mut b = AnalogSolverBridge::new_at(sim, 1., 3, PhysTime::at(tick(0)))?;
    b.bind_input(7, 0)?;

    let mut c = CircuitBuilder::new();
    let n = c.node("rc");
    c.resistor(n, GROUND, rc);
    c.capacitor(n, GROUND, 0.03);
    let port = c.norton_port(n, None, 0.13, 0.)?;
    b.add_group(Simulator::new(c.build()?, cfg, vec![], true)?)?;
    b.bind_norton_port(1, RC_SLOT, port, driver(RC_SLOT))?;
    b.add_dependency(0, 1)?;
    b.stop_at(PhysTime::at(tick(11)))?;
    Ok((b, pad, port))
}

#[derive(Default, Debug, PartialEq, Eq)]
struct Run {
    mesh: Vec<(PhysTime, u64)>,
    seals: Vec<(u64, u64, u64, u64)>,
    events: Vec<AmsBoundaryEvent>,
}

fn run(method: Method, workers: usize, restart: bool) -> Result<Run> {
    let (mut b, pad, port) = fixture(method, workers, 80.)?;
    let mut log = Run::default();
    let mut generation = 0;
    for k in 0..=11 {
        let at = PhysTime::at(tick(k));
        let mut lower = b.pinned_time();
        loop {
            match b.certify(lower, at, generation, &[0, 1])? {
                Certification::Pending => continue,
                Certification::Earliest(events) => {
                    lower = events[0].at;
                    log.events.extend(events);
                }
                Certification::Clear(_) => break,
            }
        }
        log.events.extend(b.open(tick(k))?);
        let batch = match k {
            0 => vec![
                change(7, AmsValue::scalar_1()),
                change(RC_SLOT, AmsValue::norton(0.01, 0.02)),
            ],
            4 => vec![change(7, AmsValue::scalar_0())],
            7 => vec![change(RC_SLOT, AmsValue::norton(0.01, -0.01))],
            _ => vec![],
        };
        if !batch.is_empty() {
            generation += 1;
            b.invalidate(
                generation,
                &batch.iter().map(|c| c.slot).collect::<Vec<_>>(),
            )?;
        }
        log.events.extend(b.settle(at, generation, &batch)?);
        b.seal_with_mesh(at, 0, &[pad], |t, row| log.mesh.push((t, row[0].to_bits())))?;
        let observations = |b: &AnalogSolverBridge| -> Result<_> {
            Ok((
                b.committed_trajectory_hash(),
                b.event_hash(),
                b.voltage_at(at, pad)?.to_bits(),
                b.norton_port_charge(1, port)?.to_bits(),
            ))
        };
        if restart && [0, 1, 4, 5, 7].contains(&k) {
            // Discard speculation. The image carries just the accepted anchor per group.
            let _ = b.negotiate(Some(tick(k + 3)), generation)?;
            let before = observations(&b)?;
            let readback = b.norton_port_readback(1, RC_SLOT)?;
            let image = b.checkpoint()?;
            let mut bytes = Vec::new();
            image.write_to(&mut bytes)?;
            assert!(bytes.starts_with(b"ZAMSBRCKP1"));
            assert_eq!(bytes.windows(8).filter(|w| *w == b"ZAMSCKP\0").count(), 2);
            let replayed = b.metrics().replayed_steps;
            b = fixture(method, workers, 80.)?.0;
            b.restore_checkpoint(&BridgeCheckpoint::read_from(bytes.as_slice())?)?;
            assert_eq!(before, observations(&b)?);
            assert_eq!(readback, b.norton_port_readback(1, RC_SLOT)?);
            let extra = b.metrics().replayed_steps - replayed;
            assert!(extra <= 2);
            if k == 1 {
                assert_eq!(extra, 2, "both quiet seals are interior");
            }
            if k == 4 {
                assert_eq!(extra, 1, "only the driven group landed");
            }
        }
        log.seals.push(observations(&b)?);
    }
    assert!(log
        .events
        .iter()
        .any(|e| e.slot == 1 && e.at > PhysTime::at(tick(1))));
    assert!(log.events.iter().filter(|e| e.slot == RC_SLOT).count() > 4);
    assert_eq!(event_log_hash(&log.events), b.event_hash());
    Ok(log)
}

#[test]
fn accepted_mesh_and_publications_survive_active_and_quiet_seals() -> Result<()> {
    for method in [Method::Gear2, Method::TrBdf2] {
        let reference = run(method, 1, false)?;
        for workers in [1, 20] {
            assert_eq!(run(method, workers, false)?, reference);
            assert_eq!(run(method, workers, true)?, reference);
        }
    }
    Ok(())
}

#[test]
fn damaged_image_and_incompatible_second_group_leave_destination_intact() -> Result<()> {
    let (mut b, ..) = fixture(Method::Gear2, 1, 80.)?;
    let closed = PhysTime::at(tick(1));
    b.open(tick(0))?;
    b.open(tick(1))?;
    assert!(b.checkpoint().is_err());
    b.seal(tick(1), closed)?;
    let image = b.checkpoint()?;
    let mut bytes = image.as_bytes().to_vec();
    bytes[42] ^= 1;
    assert!(BridgeCheckpoint::read_from(bytes.as_slice()).is_err());
    let (mut other, ..) = fixture(Method::Gear2, 1, 81.)?;
    let before = other.checkpoint()?;
    assert!(other.restore_checkpoint(&image).is_err());
    assert_eq!(other.checkpoint()?.as_bytes(), before.as_bytes());
    Ok(())
}

#[test]
fn previewed_corner_is_delivered_once_and_delayed_transition_continues() -> Result<()> {
    let at = |t| PhysTime::from_sec(t, 1.).unwrap();
    let build = || -> Result<_> {
        let mut c = CircuitBuilder::new();
        let p = c.node("p");
        c.voltage(
            p,
            GROUND,
            Source::Pwl(vec![(0., 0.), (0.25, 0.25), (1., 1.)]),
        );
        let out = c.node("out");
        let id = c.transition_voltage(out, GROUND, 0., 0.05, 0.2, 0.1)?;
        let receiver = cross(
            p,
            Threshold::Absolute {
                low: 0.25,
                high: 0.25,
            },
            0,
            0,
            driver(0),
        );
        let mut guard = receiver.clone().vams_event(vams::EventKind::Rising, 0.)?;
        guard.drive_transition(id, 1.)?;
        let sim = Simulator::new(
            c.build()?,
            Config {
                adaptive: false,
                initial_step: 0.25,
                max_step: 0.25,
                ..Default::default()
            },
            vec![receiver, guard],
            false,
        )?;
        Ok((AnalogSolverBridge::new(sim, 1., 3)?, out))
    };
    let run = |save| -> Result<_> {
        let (mut b, out) = build()?;
        let Certification::Earliest(preview) = b.negotiate(Some(SvTick(1)), 3)? else {
            panic!("expected corner")
        };
        assert_eq!(preview.len(), 1);
        assert_eq!(preview[0].at, at(0.25));
        let mut trace = Vec::new();
        for cut in [0.125, 0.25, 0.4, 0.75] {
            let time = at(cut);
            b.seal(SvTick(0), time)?;
            if save {
                let image = b.checkpoint()?;
                b = build()?.0;
                b.restore_checkpoint(&image)?;
            }
            if cut == 0.25 {
                // Take the lookahead observation without stepping past the seal.
                let batch = b.settle(time, 3, &[])?;
                assert_eq!(batch.len(), 1);
                assert_eq!(event_log_hash(&batch), event_log_hash(&preview));
            }
            if cut == 0.4 {
                assert!((b.voltage_at(time, out)? - 0.5).abs() < 1e-12);
            }
            assert!(matches!(
                b.certify(time, time, 3, &[0])?,
                Certification::Clear(_)
            ));
            trace.push((
                b.event_hash(),
                b.committed_trajectory_hash(),
                b.voltage_at(time, out)?.to_bits(),
            ));
        }
        // Advancing across the corner must never enqueue it a second time.
        assert!(b.open(SvTick(1))?.is_empty());
        Ok(trace)
    };
    assert_eq!(run(true)?, run(false)?);
    Ok(())
}

#[test]
fn same_second_fixed_point_inputs_preserve_norton_rounds_at_the_exact_seal() -> Result<()> {
    let (mut b, ..) = fixture(Method::Gear2, 1, 80.)?;
    b.open(tick(0))?;
    let base = PhysTime::at(tick(2));
    let next = PhysTime(base.0 + 1);
    let origin = b.pinned_time();
    assert_eq!(base.diff_sec(origin, 1.), next.diff_sec(origin, 1.));
    let drive = [change(RC_SLOT, AmsValue::norton(0.01, 0.02))];
    for at in [base, next] {
        for _ in 0..8 {
            assert_eq!(b.settle(at, 1, &drive)?.len(), 1);
        }
        b.seal(tick(2), at)?;
        let image = b.checkpoint()?;
        b = fixture(Method::Gear2, 1, 80.)?.0;
        b.restore_checkpoint(&image)?;
        assert_eq!(b.pinned_time(), at);
        assert!(b
            .settle(at, 1, &drive)
            .unwrap_err()
            .to_string()
            .contains("RNM-LOOP"));
    }
    Ok(())
}

#[test]
fn repeated_sub_ulp_corners_keep_a_checkpointable_event_clock() -> Result<()> {
    let (mut b, ..) = fixture(Method::Gear2, 1, 80.)?;
    b.open(tick(0))?;
    let base = PhysTime::at(tick(2));
    let drive = [change(RC_SLOT, AmsValue::norton(0.01, 0.02))];
    for i in 0..64 {
        // Each increment is 1/8 of a solver-clock ulp, although the full
        // sequence spans multiple ulps at this epoch-relative time.
        let at = PhysTime(base.0 + i * 1024);
        b.settle(at, 1, &drive)?;
        b.seal(tick(2), at)?;
    }
    let image = b.checkpoint()?;
    let (mut restored, ..) = fixture(Method::Gear2, 1, 80.)?;
    restored.restore_checkpoint(&image)?;
    assert_eq!(restored.pinned_time(), b.pinned_time());
    Ok(())
}

#[test]
fn group_registered_after_stop_observes_the_same_corner_before_and_after_restore() -> Result<()> {
    let build = || -> Result<_> {
        let circuit = parse_netlist("V1 p 0 PWL(0 0 1 1 2 2)")?;
        let config = Config {
            adaptive: false,
            initial_step: 0.25,
            max_step: 0.25,
            ..Default::default()
        };
        let root = Simulator::new(circuit.clone(), config.clone(), vec![], true)?;
        let mut bridge = AnalogSolverBridge::new(root, 1., 4)?;
        bridge.stop_at(PhysTime::at(SvTick(1)))?;
        let guard = cross(
            Node(0),
            Threshold::Absolute { low: 1., high: 1. },
            1,
            1,
            driver(1),
        )
        .vams_event(vams::EventKind::Rising, 0.)?;
        bridge.add_group(Simulator::new(circuit, config, vec![guard], true)?)?;
        Ok(bridge)
    };
    let mut original = build()?;
    let mut restored = build()?;
    restored.restore_checkpoint(&original.checkpoint()?)?;
    for b in [&mut original, &mut restored] {
        assert!(b.open(SvTick(1))?.is_empty());
        assert_eq!(b.group(1).unwrap().time, 1., "lookahead crossed the stop");
    }
    Ok(())
}

fn add_schur_loads(c: &mut CircuitBuilder, out: Node) -> Node {
    // Each RC load is a separate Schur block behind the output sense node.
    // Eighty loads provide work for all twenty workers during replay.
    let sense = c.node("sense");
    c.resistor(out, sense, 1.);
    for i in 0..80 {
        let load = c.node(&format!("load{i}"));
        c.resistor(sense, load, 2. + f64::from(i));
        c.capacitor(load, GROUND, 0.125);
    }
    sense
}

#[test]
fn interrupted_transition_keeps_its_origin_across_bridge_restart() -> Result<()> {
    let build = |workers| -> Result<_> {
        let mut c = CircuitBuilder::new();
        let clock = c.node("clock");
        let out = c.node("out");
        c.voltage(clock, GROUND, Source::Pwl(vec![(0., 0.), (12., 12.)]));
        let id = c.transition_voltage(out, GROUND, 0., 1., 4., 8.)?;
        let sense = add_schur_loads(&mut c, out);
        let mut guards = Vec::new();
        for (level, target) in [(1., 1.), (3., 0.), (5., -1.)] {
            let mut guard = cross(
                clock,
                Threshold::Absolute {
                    low: level,
                    high: level,
                },
                0,
                0,
                driver(0),
            )
            .vams_event(vams::EventKind::Rising, 0.)?;
            guard.drive_transition(id, target)?;
            guards.push(guard);
        }
        let config = Config {
            adaptive: false,
            initial_step: 0.25,
            max_step: 0.25,
            backend: linear::Backend::Schur {
                border: vec![sense.0],
                num_workers: workers,
            },
            osdi_workers: workers,
            ..Default::default()
        };
        let sim = Simulator::new(c.build()?, config, guards, true)?;
        Ok((AnalogSolverBridge::new(sim, 1., 3)?, out, sense))
    };
    let run = |workers, restart| -> Result<_> {
        let (mut b, out, sense) = build(workers)?;
        let mut mesh = Vec::new();
        // At 4 the rise reverses halfway to 1. At 6 the fall is retargeted
        // from 0 to -1, still using 1 as its origin, giving slope -2/8.
        for (k, expected) in [(4, 0.5), (6, 0.25), (7, 0.), (10, -0.75), (11, -1.)] {
            let at = PhysTime::at(SvTick(k));
            b.seal_with_mesh(at, 0, &[out, sense], |time, row| {
                mesh.push((time, row[0].to_bits(), row[1].to_bits()));
            })?;
            assert_eq!(b.voltage_at(at, out)?, expected);
            if restart && k == 4 {
                let image = b.checkpoint()?;
                b = build(workers)?.0;
                b.restore_checkpoint(&BridgeCheckpoint::read_from(image.as_bytes())?)?;
            }
        }
        Ok((mesh, b.committed_trajectory_hash()))
    };
    let reference = run(1, false)?;
    for workers in [1, 20] {
        assert_eq!(run(workers, false)?, reference);
        assert_eq!(run(workers, true)?, reference);
    }
    Ok(())
}

fn vams_feedback(
    workers: usize,
    passive_receiver: bool,
) -> Result<(AnalogSolverBridge, Node, Node)> {
    let mut c = CircuitBuilder::new();
    let ramp = c.node("ramp");
    let pad = c.node("feedback");
    let dd = c.node("dd");
    let out = c.node("out");
    c.voltage(dd, GROUND, Source::Dc(1.));
    c.voltage(
        ramp,
        GROUND,
        Source::Pwl(vec![(0., 0.), (0.5, 0.5), (1., 1.)]),
    );
    c.resistor(pad, GROUND, 1000.);
    c.l2e(SsL2e::new(dd, pad, GROUND, 1., Coupling::Pin4));
    let id = c.transition_voltage(out, GROUND, 0., 0.125, 0.25, 0.25)?;
    let sense = add_schur_loads(&mut c, out);
    let guard = |node, level, part| {
        cross(
            node,
            Threshold::Absolute {
                low: level,
                high: level,
            },
            part,
            7,
            driver(7),
        )
    };
    let mut bias = guard(dd, 0.5, 99).vams_event(vams::EventKind::Above, 0.)?;
    bias.drive_transition(id, 1.)?;
    // Deliberately alias the clock receiver's entire host address.
    let mut comparator = cross(
        ramp,
        Threshold::Differential {
            reference: pad,
            low: 0.5,
            high: 0.5,
        },
        1,
        7,
        driver(7),
    )
    .vams_event(vams::EventKind::Rising, 0.)?;
    comparator.drive_transition(id, 0.)?;
    let mut guards = vec![
        bias,
        comparator,
        guard(ramp, 0.1875, 1),
        guard(out, 0.25, 2),
    ];
    if passive_receiver {
        guards.push(guard(ramp, 0.5, 3));
    }
    let sim = Simulator::new(
        c.build()?,
        Config {
            adaptive: false,
            initial_step: 0.125,
            max_step: 0.125,
            backend: linear::Backend::Schur {
                border: vec![sense.0],
                num_workers: workers,
            },
            osdi_workers: workers,
            ..Default::default()
        },
        guards,
        true,
    )?;
    let mut b = AnalogSolverBridge::new(sim, 1., 3)?;
    b.bind_input(8, 0)?;
    b.set_speculation_depth(32);
    Ok((b, out, sense))
}

#[test]
fn vams_feedback_rolls_back_speculation_and_restores_delayed_assignments() -> Result<()> {
    let at = |t| PhysTime::from_sec(t, 1.).unwrap();
    let run = |workers, speculate, restore| -> Result<_> {
        let (mut b, out, sense) = vams_feedback(workers, false)?;
        let mut mesh = Vec::new();
        let mut seals = Vec::new();
        let mut events = Vec::new();
        assert_eq!(b.producers(), &[1, 2]);
        assert!(b.open(SvTick(0))?.is_empty());
        assert_eq!(b.simulator().voltage(out), 1.);
        if speculate {
            // Before the host feeds back the clock edge the comparator fires
            // at 0.5 and its delayed falling output crosses 0.25 at 0.8125.
            assert_eq!(
                b.search_prefix_slice(at(1.5), &[2], 32)?,
                PrefixSearch::Earliest(at(0.8125))
            );
            assert!(b.mesh_evictions() > 0);
            if restore {
                let image = b.checkpoint()?;
                b = vams_feedback(workers, false)?.0;
                b.restore_checkpoint(&BridgeCheckpoint::read_from(image.as_bytes())?)?;
                assert_eq!(
                    b.search_prefix_slice(at(1.5), &[2], 0)?,
                    PrefixSearch::Earliest(at(0.8125))
                );
            }
        }
        let Certification::Earliest(clock) = b.certify(at(0.), at(0.25), 0, &[1])? else {
            panic!("missing clock publication")
        };
        assert_eq!(clock.len(), 1);
        assert_eq!((clock[0].at, clock[0].seq), (at(0.1875), 1));
        events.extend(clock);
        b.invalidate(1, &[8])?;
        assert!(b
            .settle(at(0.1875), 1, &[change(8, AmsValue::scalar_1())])?
            .is_empty());
        if speculate {
            assert!(b.metrics().rollback_count > 0);
        }
        // The first assignment was speculative. Releasing feedback at 0.75
        // now triggers the internal rising guard during the zero-time jump.
        for (t, expected) in [(0.5, 1.), (0.75, 1.), (0.8125, 1.), (1., 0.5), (1.25, 0.)] {
            let time = at(t);
            if t == 0.75 {
                assert!(b
                    .settle(time, 2, &[change(8, AmsValue::scalar_0())])?
                    .is_empty());
            }
            if t < 1.25 {
                assert_eq!(
                    b.search_prefix_slice(time, &[1, 2], 32)?,
                    PrefixSearch::Clear
                );
            } else {
                let Certification::Earliest(falling) = b.certify(at(1.), time, 2, &[1, 2])? else {
                    panic!("missing comparator output")
                };
                assert_eq!(falling.len(), 1);
                assert_eq!(
                    (falling[0].at, falling[0].part, falling[0].seq),
                    (at(1.0625), 2, 1)
                );
                events.extend(falling);
            }
            b.seal_with_mesh(time, 0, &[out, sense], |stamp, row| {
                mesh.push((stamp, row[0].to_bits(), row[1].to_bits()))
            })?;
            assert_eq!(b.voltage_at(time, out)?, expected);
            seals.push((b.committed_trajectory_hash(), b.event_hash()));
            if restore {
                let image = b.checkpoint()?;
                let image = BridgeCheckpoint::read_from(image.as_bytes())?;
                b = vams_feedback(workers, false)?.0;
                b.restore_checkpoint(&image)?;
            }
        }
        assert_eq!(b.metrics().a2d_events, 2);
        assert_eq!(b.event_hash(), event_log_hash(&events));
        Ok((events, mesh, seals))
    };
    let reference = run(1, false, false)?;
    for workers in [1, 20] {
        assert_eq!(run(workers, true, false)?, reference);
        assert_eq!(run(workers, true, true)?, reference);
    }
    Ok(())
}

#[test]
fn input_at_or_after_internal_pwl_corner_replays_only_the_accepted_prefix() -> Result<()> {
    let at = |t| PhysTime::from_sec(t, 1.).unwrap();
    for drive_at in [0.5, 0.5625] {
        let (mut live, out, _) = vams_feedback(1, false)?;
        let Certification::Earliest(clock) = live.certify(at(0.), at(0.25), 0, &[1])? else {
            panic!("missing clock edge")
        };
        assert_eq!(clock.len(), 1);
        assert_eq!(
            live.search_prefix_slice(at(1.), &[2], 32)?,
            PrefixSearch::Earliest(at(0.8125))
        );
        live.seal(SvTick(0), at(0.5))?;
        let mut resumed = vams_feedback(1, false)?.0;
        resumed.restore_checkpoint(&live.checkpoint()?)?;

        // At the exact corner feedback can preempt the unobserved outgoing
        // crossing. A later input must replay the crossing and its delayed ramp.
        for b in [&mut live, &mut resumed] {
            assert!(b
                .settle(at(drive_at), 1, &[change(8, AmsValue::scalar_1())])?
                .is_empty());
            let events = b.open(SvTick(1))?;
            if drive_at == 0.5 {
                assert!(events.is_empty());
            } else {
                assert_eq!(events.len(), 1);
                assert_eq!((events[0].part, events[0].at), (2, at(0.8125)));
            }
            b.seal(SvTick(1), at(1.))?;
            assert_eq!(
                b.voltage_at(at(1.), out)?,
                if drive_at == 0.5 { 1. } else { 0. }
            );
        }
        assert_eq!(live.event_hash(), resumed.event_hash());
        assert_eq!(
            live.committed_trajectory_hash(),
            resumed.committed_trajectory_hash()
        );
    }
    Ok(())
}

#[test]
fn passive_receiver_at_exact_corner_preserves_feedback_preemption() -> Result<()> {
    let at = |t| PhysTime::from_sec(t, 1.).unwrap();
    let edge = at(0.5);
    for workers in [1, 20] {
        for (receiver, consume) in [(false, false), (true, false), (true, true)] {
            let (mut live, out, _) = vams_feedback(workers, receiver)?;
            assert!(matches!(
                live.certify(at(0.), at(0.25), 0, &[1])?,
                Certification::Earliest(_)
            ));
            if consume {
                let Certification::Earliest(events) = live.certify(at(0.25), at(1.), 0, &[3])?
                else {
                    panic!("missing passive receiver crossing");
                };
                assert_eq!(events.len(), 1);
                assert_eq!((events[0].part, events[0].at), (3, edge));
            }
            assert_eq!(
                live.search_prefix_slice(at(1.), &[2], 32)?,
                PrefixSearch::Earliest(at(0.8125))
            );
            live.seal(SvTick(0), edge)?;
            let mut resumed = vams_feedback(workers, receiver)?.0;
            resumed.restore_checkpoint(&live.checkpoint()?)?;
            for bridge in [&mut live, &mut resumed] {
                let batch = bridge.settle(edge, 1, &[change(8, AmsValue::scalar_1())])?;
                if receiver && !consume {
                    assert_eq!(batch.len(), 1);
                    assert_eq!((batch[0].part, batch[0].at), (3, edge));
                } else {
                    assert!(batch.is_empty());
                }
                if receiver {
                    assert_eq!(
                        bridge.simulator().guards.last().unwrap().state(),
                        Logic::High
                    );
                }
                // A second drive at the same stamp starts from the first
                // drive's settled guard memory, even after the ring is cleared.
                let replays = bridge.metrics().replayed_steps;
                let mut drive = change(8, AmsValue::scalar_1());
                drive.strength.push((5, 5));
                assert!(bridge.settle(edge, 2, &[drive])?.is_empty());
                assert_eq!(bridge.metrics().replayed_steps, replays);
                assert!(bridge.open(SvTick(1))?.is_empty());
                bridge.seal(SvTick(1), at(1.))?;
                assert_eq!(bridge.voltage_at(at(1.), out)?, 1.);
            }
        }
    }
    Ok(())
}

#[path = "../bridge_checkpoint/sampled.rs"]
mod sampled;

#[test]
fn settled_initial_driver_restores_before_first_ramped_edge() -> Result<()> {
    let build = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let dd = b.node("dd");
        let pad = b.node("pad");
        b.voltage(dd, GROUND, Source::Dc(1.));
        b.resistor(pad, GROUND, 50.);
        let mut d = SsL2e::new(dd, pad, GROUND, 50., Coupling::Pin4);
        d.trise = Some(2e-12);
        d.tfall = Some(1e-12);
        d.drive(-2e-12, Logic::Low, 6, 6);
        let id = b.l2e(d);
        let config = Config {
            osdi_workers: workers,
            ..Config::default()
        };
        let sim = Simulator::new(b.build()?, config, vec![], false)?;
        let mut bridge = AnalogSolverBridge::new(sim, 1e-12, 3)?;
        bridge.bind_input(7, id)?;
        Ok((bridge, pad))
    };
    let trace = |workers, restart| -> Result<_> {
        let (mut b, pad) = build(workers)?;
        b.open(SvTick(0))?;
        b.seal(SvTick(1), PhysTime::at(SvTick(1)))?;
        if restart {
            let image = b.checkpoint()?;
            b = build(workers)?.0;
            b.restore_checkpoint(&BridgeCheckpoint::read_from(image.as_bytes())?)?;
        }
        let change = change(7, AmsValue::scalar_1());
        b.invalidate(1, &[7])?;
        b.settle(PhysTime::at(SvTick(2)), 1, &[change])?;
        let mut samples = Vec::new();
        for tick in [2, 3, 4] {
            let at = PhysTime::at(SvTick(tick));
            b.seal(SvTick(tick), at)?;
            samples.push(b.voltage_at(at, pad)?.to_bits());
        }
        assert!(samples[0] < samples[1] && samples[1] < samples[2]);
        Ok((samples, b.committed_trajectory_hash()))
    };
    let original = trace(1, false)?;
    for workers in [1, 20] {
        assert_eq!(original, trace(workers, true)?);
    }
    Ok(())
}
