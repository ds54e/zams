use super::*;
use crate::{above, CircuitBuilder, Config, Source, Threshold, GROUND};
use std::io::Cursor;

fn fixture() -> Result<AnalogSolverBridge> {
    let mut c = CircuitBuilder::new();
    let node = c.node("pad");
    c.voltage(node, GROUND, Source::Pwl(vec![(0., 1.), (1., 2.)]));
    let port = c.norton_port(node, None, 0.125, 0.)?;
    let driver = AmsDriverHandle {
        net: AmsSignalId(9),
        ordinal: 1,
    };
    let guard = above(
        node,
        Threshold::Absolute {
            low: 0.25,
            high: 0.5,
        },
        2,
        7,
        driver,
    );
    let sim = Simulator::new(
        c.build()?,
        Config {
            adaptive: false,
            initial_step: 0.25,
            max_step: 0.25,
            ..Default::default()
        },
        vec![guard],
        true,
    )?;
    let mut b = AnalogSolverBridge::new(sim, 1., 4)?;
    b.bind_norton_port(0, 8, port, driver)?;
    Ok(b)
}

#[test]
fn checkpoint_replays_anchor_promotion_independently_of_lookahead() -> Result<()> {
    for flags in [[true, false], [false, true]] {
        let mut source = fixture()?;
        let group = &mut source.groups[0];
        group.sim.circuit.set_dense_promoted(flags);
        group.anchor.state = group.sim.snapshot()?;
        group.sim.circuit.set_dense_promoted([true; 2]);

        let image = source.checkpoint()?;
        let mut resumed = fixture()?;
        resumed.restore_checkpoint(&image)?;
        assert_eq!(resumed.groups[0].sim.circuit.dense_promoted(), flags);
        assert_eq!(
            source.committed_trajectory_hash(),
            resumed.committed_trajectory_hash()
        );

        let group = &mut source.groups[0];
        let replay = group.sim.replay(&group.anchor.state)?;
        assert_eq!(replay.circuit.dense_promoted(), flags);
        assert_eq!(group.sim.circuit.dense_promoted(), [true; 2]);
        group.sim.restore(&group.anchor.state)?;
        assert_eq!(group.sim.circuit.dense_promoted(), flags);
    }
    Ok(())
}

// Binary64 encodings of one host tick in seconds.
const TICK_QUANTA: [(f64, u64); 3] = [
    (1e-12, 0x3d71_9799_812d_ea11),
    (1e-13, 0x3d3c_25c2_6849_7682),
    (1e-14, 0x3d06_849b_86a1_2b9b),
];

fn rc_bridge(tick_sec: f64, workers: usize) -> Result<(AnalogSolverBridge, crate::Node)> {
    let mut c = CircuitBuilder::new();
    let input = c.node("in");
    let output = c.node("out");
    c.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (8e-12, 1.)]));
    c.resistor(input, output, 1000.);
    c.capacitor(output, GROUND, 2e-15);
    let guard = above(
        input,
        Threshold::Absolute {
            low: 0.25,
            high: 0.5,
        },
        0,
        0,
        AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 1,
        },
    );
    let config = Config {
        adaptive: false,
        initial_step: 2e-12,
        max_step: 2e-12,
        osdi_workers: workers,
        ..Config::default()
    };
    let sim = Simulator::new(c.build()?, config, vec![guard], false)?;
    Ok((AnalogSolverBridge::new(sim, tick_sec, 4)?, output))
}

#[test]
fn checkpoint_routes_by_exact_tick_quantum() -> Result<()> {
    for (tick_sec, bits) in TICK_QUANTA {
        let (source, _) = rc_bridge(tick_sec, 1)?;
        let tick = PhysTime::at(SvTick(1));
        let timeline = &source.groups[0];
        assert_eq!(source.tick_sec().to_bits(), bits);
        assert_eq!(timeline.seconds(tick).to_bits(), bits);
        assert_eq!(timeline.physical(f64::from_bits(bits))?, tick);

        let image = source.checkpoint()?;
        let bytes = image.as_bytes().strip_prefix(b"ZAMSBRCKP1").unwrap();
        assert_eq!(Decoder(bytes).word()?, source.routing_hash());
        let image = BridgeCheckpoint::read_from(image.as_bytes())?;
        // Even a one-ULP change in an otherwise identical setup is incompatible.
        for other in TICK_QUANTA
            .map(|(q, _)| q)
            .into_iter()
            .chain([f64::from_bits(bits + 1)])
        {
            let (mut destination, _) = rc_bridge(other, 1)?;
            if other == tick_sec {
                destination.restore_checkpoint(&image)?;
                continue;
            }
            assert_ne!(source.routing_hash(), destination.routing_hash());
            let before = destination.checkpoint()?;
            let err = destination.restore_checkpoint(&image).unwrap_err();
            assert!(
                err.to_string().contains("routing or timebase mismatch"),
                "{err}"
            );
            assert_eq!(before.as_bytes(), destination.checkpoint()?.as_bytes());
        }
    }
    Ok(())
}

#[test]
fn tick_quanta_checkpoint_continuation_is_bit_exact_at_one_and_twenty_workers() -> Result<()> {
    for ((tick_sec, _), ticks_per_ps) in TICK_QUANTA.into_iter().zip([1, 10, 100]) {
        let run = |workers, restart| -> Result<_> {
            let (mut b, out) = rc_bridge(tick_sec, workers)?;
            let mut mesh = Vec::new();
            let mut events = Vec::new();
            let mut seals = Vec::new();
            // The 2 ps mesh places the 1 ps seal inside the first step and
            // the 4 ps seal at an accepted endpoint with a guard crossing.
            for ps in [0, 1, 4, 7, 8] {
                let at = PhysTime::at(SvTick(ps * ticks_per_ps));
                events.extend(b.drain_through(at, &[0])?);
                b.seal_with_mesh(at, 0, &[out], |t, row| mesh.push((t, row[0].to_bits())))?;
                let sample = b.voltage_at(at, out)?.to_bits();
                if restart && (ps == 1 || ps == 4) {
                    let mut bytes = Vec::new();
                    b.checkpoint()?.write_to(&mut bytes)?;
                    b = rc_bridge(tick_sec, workers)?.0;
                    b.restore_checkpoint(&BridgeCheckpoint::read_from(bytes.as_slice())?)?;
                    assert_eq!(b.pinned_time(), at);
                    assert_eq!(b.voltage_at(at, out)?.to_bits(), sample);
                }
                seals.push((sample, b.committed_trajectory_hash(), b.event_hash()));
            }
            assert!(events
                .iter()
                .any(|e| e.at == PhysTime::at(SvTick(4 * ticks_per_ps))));
            assert!(f64::from_bits(seals.last().unwrap().0) > 0.5);
            Ok((mesh, events, seals))
        };
        let reference = run(1, false)?;
        for (workers, restart) in [(1, true), (20, false), (20, true)] {
            assert_eq!(
                run(workers, restart)?,
                reference,
                "{tick_sec:e}s {workers}T restart={restart}"
            );
        }
    }
    Ok(())
}

// Encode the malformed source through the regular writer to give every case
// a valid checksum. Compare the entire destination image after a failed restore.
fn rejects(source: &AnalogSolverBridge, dest: &mut AnalogSolverBridge) -> Result<()> {
    let before = dest.checkpoint()?;
    let image = source.checkpoint()?;
    let decoded = BridgeCheckpoint::read_from(image.as_bytes())?;
    assert!(dest.restore_checkpoint(&decoded).is_err());
    assert_eq!(dest.checkpoint()?.as_bytes(), before.as_bytes());
    Ok(())
}

#[test]
fn validates_header_before_body_and_limits_stream_reads() -> Result<()> {
    let mut wrong = Cursor::new([0u8; 128]);
    assert!(BridgeCheckpoint::read_from(&mut wrong).is_err());
    assert_eq!(wrong.position(), MAGIC.len() as u64);

    let image = fixture()?.checkpoint()?;
    let bytes = image.as_bytes();
    assert_eq!(
        BridgeCheckpoint::read_limited(bytes, bytes.len())?.as_bytes(),
        bytes
    );
    let mut long = Cursor::new(bytes);
    let err = BridgeCheckpoint::read_limited(&mut long, 64).unwrap_err();
    assert!(err.to_string().contains("image-size limit"), "{err}");
    assert_eq!(long.position(), 65);
    Ok(())
}

#[test]
fn queued_guard_and_norton_records_must_match_their_routes() -> Result<()> {
    let mut src = fixture()?;
    let mut dest = fixture()?;
    dest.restore_checkpoint(&src.checkpoint()?)?;
    type Mutation = (usize, fn(&mut Publication));
    let mutations: &[Mutation] = &[
        (0, |e| e.part = 0),
        (0, |e| e.slot = 8),
        (0, |e| e.driver.ordinal += 1),
        (0, |e| e.norton_sample = Some((0., 0.))),
        (0, |e| e.time = -1.),
        (0, |e| e.time = 1.),
        (1, |e| e.driver.net.0 += 1),
        (1, |e| e.value = AmsValue::scalar_1()),
        (1, |e| e.value = AmsValue::norton(-1., 0.)),
        (1, |e| {
            e.value = AmsValue::norton(crate::DEFAULT_NORTON_G_PUB, f64::INFINITY)
        }),
        (1, |e| e.norton_sample = None),
        (1, |e| e.norton_sample = Some((f64::NAN, 0.))),
        (1, |e| e.norton_sample = Some((0., 5.))),
        (1, |e| e.time = f64::NAN),
    ];
    for &(index, mutate) in mutations {
        let original = src.groups[0].queue[index].event.clone();
        mutate(&mut src.groups[0].queue[index].event);
        rejects(&src, &mut dest)?;
        src.groups[0].queue[index].event = original;
    }
    src.seal(SvTick(1), PhysTime::at(SvTick(1)))?;
    dest.restore_checkpoint(&src.checkpoint()?)?;
    let queue = &mut src.groups[0].queue;
    assert!(queue.back().unwrap().at > queue[0].at);
    let last = queue.len() - 1;
    queue.swap(0, last);
    rejects(&src, &mut dest)
}

#[test]
fn delivered_records_and_producers_must_match_registered_bindings() -> Result<()> {
    let mut src = fixture()?;
    let mut dest = fixture()?;
    assert_eq!(src.open(SvTick(0))?.len(), 2);
    dest.restore_checkpoint(&src.checkpoint()?)?;
    let key = (0, 8);
    let mut delivery = src.groups[0].delivered.remove(&key).unwrap();
    let sample = delivery.norton_sample;
    for (route, s, time) in [
        ((1, 8), sample, 0.),
        ((0, 7), sample, 0.),
        (key, None, 0.),
        (key, Some((0., f64::INFINITY)), 0.),
        (key, sample, f64::NAN),
        (key, sample, 0.5),
    ] {
        delivery.time = time;
        delivery.norton_sample = s;
        src.groups[0].delivered.insert(route, delivery);
        rejects(&src, &mut dest)?;
        delivery = src.groups[0].delivered.remove(&route).unwrap();
    }
    delivery.time = 0.;
    delivery.norton_sample = sample;
    src.groups[0].delivered.insert(key, delivery);
    src.groups[0]
        .delivered
        .get_mut(&(2, 7))
        .unwrap()
        .norton_sample = sample;
    rejects(&src, &mut dest)?;
    src.groups[0]
        .delivered
        .get_mut(&(2, 7))
        .unwrap()
        .norton_sample = None;
    src.producers[1] = 99;
    rejects(&src, &mut dest)?;
    src.producers[1] = 2;
    src.seq.insert(99, Sequence::default());
    rejects(&src, &mut dest)
}

#[test]
fn inconsistent_group_stops_reject_save_and_restore() -> Result<()> {
    let mut b = fixture()?;
    let c = crate::parse_netlist("R1 in 0 1")?;
    b.add_group(Simulator::new(c, Config::default(), vec![], true)?)?;
    b.stop_at(PhysTime::at(SvTick(1)))?;
    let valid = b.checkpoint()?;
    b.groups[1].stop = None;
    assert!(b.checkpoint().is_err());
    assert!(b.restore_checkpoint(&valid).is_err());
    assert_eq!(b.groups[1].stop, None);
    Ok(())
}

#[test]
fn destination_stop_must_match_the_image() -> Result<()> {
    let mut finite = fixture()?;
    let mut unbounded = fixture()?;
    finite.stop_at(PhysTime::at(SvTick(3)))?;
    rejects(&finite, &mut unbounded)?;
    rejects(&unbounded, &mut finite)?;
    let mut longer = fixture()?;
    longer.stop_at(PhysTime::at(SvTick(4)))?;
    rejects(&finite, &mut longer)?;
    rejects(&longer, &mut finite)
}

#[test]
fn unchanged_drive_cut_reproduces_budget_limited_deadlines() -> Result<()> {
    fn bridge() -> Result<AnalogSolverBridge> {
        let mut c = CircuitBuilder::new();
        let pad = c.node("pad");
        // Source corners keep the mesh at 1/32 tick, well below max_step.
        let knots = (0..=1024)
            .map(|i| {
                let time = f64::from(i) / 32.;
                (time, time.min(1.))
            })
            .collect();
        c.voltage(pad, GROUND, Source::Pwl(knots));
        let guard = above(
            pad,
            Threshold::Absolute {
                low: 0.25,
                high: 0.5,
            },
            0,
            0,
            AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal: 1,
            },
        );
        let sim = Simulator::new(
            c.build()?,
            Config {
                initial_step: 1.,
                max_step: 1.,
                adaptive: false,
                ..Config::default()
            },
            vec![guard],
            false,
        )?;
        let mut b = AnalogSolverBridge::new(sim, 1., 8)?;
        b.set_speculation_depth(64);
        b.stop_at(PhysTime::at(SvTick(32)))?;
        Ok(b)
    }
    let stop = Some(SvTick(32));
    let mut live = bridge()?;
    live.open(SvTick(0))?;
    assert!(matches!(
        live.negotiate(stop, 0)?,
        Certification::Earliest(_)
    ));
    assert_eq!(live.open(SvTick(1))?.len(), 1);
    let cut = PhysTime::at(SvTick(1));
    live.settle(cut, 0, &[])?;
    live.seal(SvTick(1), cut)?;
    assert!(live.groups[0].through > cut);
    let mut restored = bridge()?;
    restored.restore_checkpoint(&live.checkpoint()?)?;

    // Round the explored time down to a whole tick after four 64-step polls.
    for expected in [SvTick(10), SvTick(18)] {
        for b in [&mut live, &mut restored] {
            for _ in 0..4 {
                assert!(matches!(b.negotiate(stop, 0)?, Certification::Pending));
            }
            let deadline = SvTick(b.simulator().time.floor() as u64);
            assert!(matches!(
                b.negotiate(Some(deadline), 0)?,
                Certification::Clear(_)
            ));
            assert!(b.open(deadline)?.is_empty());
            b.seal(deadline, PhysTime::at(deadline))?;
            assert_eq!(deadline, expected);
        }
        assert_eq!(live.groups[0].through, restored.groups[0].through);
        assert_eq!(
            live.committed_trajectory_hash(),
            restored.committed_trajectory_hash()
        );
        assert_eq!(live.event_hash(), restored.event_hash());
    }
    Ok(())
}

#[test]
fn interior_cut_rebuilds_each_groups_lookahead_and_pending_publications() -> Result<()> {
    let build = || -> Result<_> {
        let mut b = fixture()?;
        let second = b.add_group(fixture()?.groups.remove(0).sim)?;
        let binding = b.groups[0].bindings[&8];
        b.bind_norton_port(second, 9, binding.port, binding.driver)?;
        b.set_speculation_depth(64);
        Ok(b)
    };
    let mut live = build()?;
    live.open(SvTick(0))?;
    let horizons = [0.75, 1.5];
    for (g, horizon) in live.groups.iter_mut().zip(horizons) {
        g.advance(PhysTime::from_sec(horizon, 1.)?)?;
    }
    let cut = PhysTime::from_sec(0.125, 1.)?;
    live.seal(SvTick(0), cut)?;
    let mut restored = build()?;
    restored.restore_checkpoint(&live.checkpoint()?)?;
    assert_eq!(restored.producers(), [0, 1, 2]);
    assert_eq!(restored.producers(), live.producers());
    assert!(restored.lookahead_frontier().eq(live.lookahead_frontier()));
    for (g, horizon) in restored.groups.iter().zip(horizons) {
        assert_eq!(g.sim.time, horizon);
    }
    let end = PhysTime::at(SvTick(1));
    let producers = live.producers().to_vec();
    let batch = live.drain_through(end, &producers)?;
    assert!(!batch.is_empty());
    assert_eq!(restored.drain_through(end, &producers)?, batch);
    for b in [&mut live, &mut restored] {
        b.invalidate(1, &[99])?;
        b.seal(SvTick(1), end)?;
    }
    assert_eq!(live.metrics().wasted_steps, restored.metrics().wasted_steps);
    assert_eq!(
        live.committed_trajectory_hash(),
        restored.committed_trajectory_hash()
    );
    Ok(())
}

#[test]
fn nonfinite_accepted_norton_state_rejects_the_nested_checkpoint() -> Result<()> {
    let mut dest = fixture()?;
    for field in 0..3 {
        let mut src = fixture()?;
        let g = &mut src.groups[0];
        let n = &mut g.sim.norton[0];
        match field {
            0 => n.v_pub = f64::NAN,
            1 => n.i_pub = f64::INFINITY,
            _ => n.charge = f64::NEG_INFINITY,
        }
        g.anchor.state = g.sim.snapshot()?;
        rejects(&src, &mut dest)?;
    }
    Ok(())
}

#[test]
fn norton_slots_are_unique_across_groups() -> Result<()> {
    let mut b = fixture()?;
    let sim = fixture()?.groups.remove(0).sim;
    let group = b.add_group(sim)?;
    let binding = b.groups[0].bindings[&8];
    let err = b
        .bind_norton_port(group, 8, binding.port, binding.driver)
        .unwrap_err();
    assert!(err.to_string().contains("duplicate Norton"));
    b.bind_norton_port(group, 9, binding.port, binding.driver)?;
    Ok(())
}

#[test]
fn mesh_overshoot_does_not_extend_sealable_interval() -> Result<()> {
    let mut b = fixture()?;
    let stop = PhysTime::from_sec(0.125, 1.)?;
    b.stop_at(stop)?;
    b.seal(SvTick(0), stop)?;
    assert!(b.groups[0].through > stop);
    let before = b.checkpoint()?;
    let past = PhysTime(stop.0 + 1);
    assert!(b.seal(SvTick(0), past).is_err());
    assert!(b
        .seal_with_mesh(past, 0, &[], |_, _| unreachable!())
        .is_err());
    assert_eq!(b.checkpoint()?.as_bytes(), before.as_bytes());
    Ok(())
}

fn ramp_fixture(duration: f64, depth: usize) -> Result<(AnalogSolverBridge, NortonPortId)> {
    let mut c = CircuitBuilder::new();
    let node = c.node("v");
    c.voltage(node, GROUND, Source::Pwl(vec![(0., 0.), (16., 16.)]));
    let port = c.norton_port_with_ramp(node, None, 0.5, 0., duration)?;
    let mut circuit = c.build()?;
    AnalogSolverBridge::register_dc_drive(
        &mut circuit,
        port,
        DcDrive::Norton { dc_g: 2., dc_j: 0. },
    )?;
    let sim = Simulator::new(
        circuit,
        Config {
            adaptive: false,
            method: crate::Method::TrBdf2,
            initial_step: 4.,
            max_step: 4.,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let mut b = AnalogSolverBridge::new(sim, 1., 3)?;
    b.bind_norton_port(
        0,
        8,
        port,
        AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 0,
        },
    )?;
    b.set_speculation_depth(depth);
    Ok((b, port))
}

#[test]
fn norton_ramp_checkpoint_replays_dense_seals_publications_and_release() -> Result<()> {
    let run = |depth, restart| -> Result<_> {
        let (mut b, port) = ramp_fixture(8., depth)?;
        let mut events = Vec::new();
        let mut ledger = Vec::new();
        let mut generation = 0;
        for k in [0, 1, 2, 3, 6, 9, 10, 12] {
            let at = PhysTime::at(SvTick(k));
            let incoming = b.drain_through(at, &[0])?;
            for event in &incoming {
                let t = event.at.diff_sec(PhysTime(0), 1.);
                let (g, j) = if t <= 2. {
                    (2. + 0.25 * t, t)
                } else {
                    let left = (1. - (t - 2.) / 8.).max(0.);
                    (2.5 * left, 2. * left)
                };
                let AmsValue::Norton { j: published, .. } = event.drive.value else {
                    panic!()
                };
                let expected = (crate::DEFAULT_NORTON_G_PUB + g) * t - j;
                assert!((published - expected).abs() < 1e-12, "t={t}, j={published}");
            }
            events.extend(incoming);
            if k == 0 || k == 2 {
                let target = if k == 0 { (4., 8.) } else { (0., 0.) };
                generation += 1;
                let batch = b.settle(
                    at,
                    generation,
                    &[BoundaryChange {
                        slot: 8,
                        value: AmsValue::norton(target.0, target.1),
                        strength: vec![],
                        forced_bits: vec![],
                    }],
                )?;
                assert_eq!(batch.len(), 1);
                events.extend(batch);
            }
            b.seal(SvTick(k), at)?;
            let charge = b.norton_port_charge(0, port)?;
            if k == 1 {
                // i(t) = t + t²/4. Its first-stage current chord through
                // t = 0 and t = 4γ has slope 1 + γ. Seal at t = 1.
                let expected = 0.5 * (1. + crate::GAMMA);
                assert!((charge - expected).abs() < 1e-13);
            }
            ledger.push((
                charge.to_bits(),
                b.committed_trajectory_hash(),
                b.event_hash(),
            ));
            if restart && [0, 1, 2, 3, 10].contains(&k) {
                let image = b.checkpoint()?;
                let (mut restored, _) = ramp_fixture(8., depth)?;
                restored.restore_checkpoint(&BridgeCheckpoint::read_from(image.as_bytes())?)?;
                assert_eq!(
                    restored.norton_port_charge(0, port)?.to_bits(),
                    charge.to_bits()
                );
                b = restored;
            }
        }
        assert!(events.len() >= 24);
        Ok((ledger, events))
    };
    for depth in [usize::MAX, 4] {
        assert_eq!(run(depth, true)?, run(depth, false)?);
    }
    Ok(())
}

#[test]
fn malformed_norton_ramp_trailer_rejects_restore_atomically() -> Result<()> {
    let (src, _) = ramp_fixture(8., 4)?;
    let (mut dest, _) = ramp_fixture(8., 4)?;
    let original = src.checkpoint()?;
    let before = dest.checkpoint()?;
    for (field, value) in [(0, -1.), (0, 1.), (1, -1.), (2, f64::NAN)] {
        let mut bytes = original.as_bytes().to_vec();
        let data = bytes.len() - 8;
        let start = data - RAMP_RECORD_BYTES;
        assert_eq!(&bytes[start - 8..start], NORTON_RAMPS);
        let i = start + 8 * field;
        bytes[i..i + 8].copy_from_slice(&value.to_le_bytes());
        let checksum = fnv1a(FNV_OFFSET, &bytes[..data]);
        bytes[data..].copy_from_slice(&checksum.to_le_bytes());
        let image = BridgeCheckpoint::read_from(&bytes[..])?;
        assert!(dest.restore_checkpoint(&image).is_err());
        assert_eq!(before.as_bytes(), dest.checkpoint()?.as_bytes());
    }
    for duration in [0., 4.] {
        let (mut other, _) = ramp_fixture(duration, 4)?;
        assert!(other.restore_checkpoint(&original).is_err());
        assert!(dest.restore_checkpoint(&other.checkpoint()?).is_err());
    }
    Ok(())
}
