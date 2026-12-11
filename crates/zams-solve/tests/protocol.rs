use zams_solve::{api::*, *};

fn handle(i: u32) -> AmsDriverHandle {
    AmsDriverHandle {
        net: AmsSignalId(i as usize),
        ordinal: 0,
    }
}
fn fixed(h: f64) -> Config {
    Config {
        adaptive: false,
        initial_step: h,
        max_step: h,
        ..Default::default()
    }
}
fn stimulus(slot: u32) -> BoundaryChange {
    BoundaryChange {
        slot,
        value: AmsValue::scalar_1(),
        strength: vec![(6, 6)],
        forced_bits: vec![0],
    }
}
fn wave(part: u32, slot: u32, level: f64) -> Simulator {
    let c = parse_netlist("V1 p 0 PWL(0 0 1 1 2 0 3 0)").unwrap();
    let g = cross(
        Node(0),
        Threshold::Absolute {
            low: level,
            high: level,
        },
        part,
        slot,
        handle(slot),
    );
    Simulator::new(c, fixed(0.125), vec![g], false).unwrap()
}
#[test]
fn equal_time_canonical_publication_and_pinned_epoch() {
    let epoch = SvTick((1 << 53) + 7);
    let base = PhysTime::at(epoch);
    let mut b = AnalogSolverBridge::new_at(wave(4, 3, 0.5), 1., 100, base).unwrap();
    b.add_group(wave(4, 1, 0.5)).unwrap();
    b.stop_at(PhysTime::at(SvTick(epoch.0 + 3))).unwrap();
    let upper = PhysTime::slot_upper_bound(epoch).unwrap();
    assert!(b.open(epoch).unwrap().is_empty());
    assert!(b.settle(base, 0, &[]).unwrap().is_empty());
    assert!(
        matches!(b.certify(base,upper,0,&[4,9]).unwrap(),Certification::Clear(p) if p.iter().all(|p|p.published_seq==0 && p.through==upper))
    );
    b.seal(epoch, base).unwrap();
    let preview = match b.negotiate(None, 0).unwrap() {
        Certification::Earliest(e) => e,
        _ => panic!("expected event at half tick"),
    };
    assert_eq!(preview.len(), 2);
    assert_eq!(
        (
            preview[0].slot,
            preview[0].seq,
            preview[1].slot,
            preview[1].seq
        ),
        (1, 1, 3, 2)
    );
    assert_eq!(preview[0].at, upper);
    assert_eq!(
        b.negotiate(Some(SvTick(epoch.0 + 2)), 0).unwrap(),
        Certification::Earliest(preview.clone())
    );
    let k = SvTick(epoch.0 + 1);
    assert_eq!(b.open(k).unwrap(), preview);
    let phi = PhysTime::at(k);
    let upper = PhysTime::slot_upper_bound(k).unwrap();
    assert!(
        matches!(b.certify(phi,upper,0,&[4,9]).unwrap(),Certification::Clear(p) if p[0].published_seq==2 && p[1].published_seq==0)
    );
    b.seal(k, phi).unwrap();
    let k = SvTick(k.0 + 1);
    let e = b.open(k).unwrap();
    assert_eq!(e.len(), 2);
    assert_eq!(e[1].seq, 4);
    assert_eq!(e[0].at, upper);
    let phi = PhysTime::at(k);
    let upper = PhysTime::slot_upper_bound(k).unwrap();
    assert!(
        matches!(b.certify(phi,upper,0,&[4,9]).unwrap(),Certification::Clear(p) if p[0].published_seq==4)
    );
    b.seal(k, phi).unwrap();
    assert!(
        matches!(b.negotiate(None,0).unwrap(),Certification::Clear(p) if p.iter().all(|p|p.through==PhysTime(u128::MAX)))
    );
}

#[test]
fn earliest_horizon_agreement_across_independent_integrators() {
    let mut b = AnalogSolverBridge::new(wave(4, 0, 0.375), 1., 20).unwrap();
    b.add_group(wave(7, 1, 0.25)).unwrap();
    b.open(SvTick(0)).unwrap();
    let mut phi = PhysTime(0);
    let upper = PhysTime::slot_upper_bound(SvTick(0)).unwrap();
    for (part, time) in [(7, 0.25), (4, 0.375)] {
        let e = match b.certify(phi, upper, 0, &[4, 7]).unwrap() {
            Certification::Earliest(e) => e,
            _ => panic!(),
        };
        assert_eq!((e.len(), e[0].part, e[0].seq), (1, part, 1));
        phi = e[0].at;
        assert_eq!(phi, PhysTime::from_sec(time, 1.).unwrap());
        for i in 0..2 {
            assert!(b.group(i).unwrap().time >= time)
        }
        assert!(b.settle(phi, 0, &[]).unwrap().is_empty());
    }
    assert!(
        matches!(b.certify(phi,upper,0,&[4,7]).unwrap(),Certification::Clear(p) if p.iter().all(|p|p.published_seq==1))
    );
}

fn controlled(part: u32) -> Simulator {
    let mut b = CircuitBuilder::new();
    let dd = b.node("dd");
    let p = b.node("pad");
    b.voltage(dd, GROUND, Source::Dc(1.));
    let mut d = SsL2e::new(dd, p, GROUND, 50., Coupling::Pin4);
    d.drive(0., Logic::Low, 6, 6);
    b.l2e(d);
    let g = above(
        p,
        Threshold::Absolute {
            low: 0.3,
            high: 0.7,
        },
        part,
        part + 10,
        handle(part + 10),
    );
    Simulator::new(b.build().unwrap(), fixed(0.125), vec![g], false).unwrap()
}
#[test]
fn transitive_invalidation_generation_and_instantaneous_settle() {
    let mut b = AnalogSolverBridge::new(controlled(0), 1., 30).unwrap();
    for i in 1..4 {
        assert_eq!(b.add_group(controlled(i)).unwrap(), i as usize)
    }
    b.bind_input(0, 0).unwrap();
    b.add_dependency(0, 1).unwrap();
    b.add_dependency(1, 2).unwrap();
    let phi = PhysTime(0);
    let k = SvTick(0);
    let upper = PhysTime::slot_upper_bound(k).unwrap();
    b.open(k).unwrap();
    assert!(matches!(
        b.certify(phi, upper, 0, &[0, 1, 2, 3]).unwrap(),
        Certification::Clear(_)
    ));
    b.invalidate(1, &[0]).unwrap();
    for i in 0..3 {
        assert_eq!(b.group(i).unwrap().time, 0.)
    }
    assert_eq!(b.group(3).unwrap().time, 0.5);
    let e = b.settle(phi, 1, &[stimulus(0)]).unwrap();
    assert_eq!(e.len(), 1);
    assert_eq!((e[0].at, e[0].seq, e[0].generation), (phi, 1, 1));
    assert_eq!(e[0].drive.value, AmsValue::scalar_1());
    assert!(b.settle(phi, 1, &[]).unwrap().is_empty());
    let p = b.certify(phi, upper, 1, &[0, 1, 2, 3]).unwrap();
    assert!(
        matches!(p,Certification::Clear(p) if p[0].published_seq==1 && p[1..].iter().all(|p|p.published_seq==0))
    );
    let mut low = stimulus(0);
    low.value = AmsValue::scalar_0();
    let e = b.settle(phi, 2, &[low]).unwrap();
    assert_eq!((e[0].generation, e[0].seq), (2, 1));
    assert!(b.certify(phi, upper, 1, &[0]).is_err());
}

#[test]
fn above_initial_event_and_quiescent_proof_to_infinity() {
    let c = parse_netlist("V1 p 0 1").unwrap();
    let g = above(
        Node(0),
        Threshold::Absolute {
            low: 0.4,
            high: 0.6,
        },
        1,
        0,
        handle(0),
    );
    let s = Simulator::new(c, fixed(0.25), vec![g], false).unwrap();
    let mut b = AnalogSolverBridge::new(s, 1., 4).unwrap();
    let e = b.open(SvTick(0)).unwrap();
    assert_eq!(e.len(), 1);
    assert_eq!(e[0].at, PhysTime(0));
    assert_eq!(e[0].drive.value, AmsValue::scalar_1());
    let upper = PhysTime::slot_upper_bound(SvTick(0)).unwrap();
    b.certify(PhysTime(0), upper, 0, &[1]).unwrap();
    b.seal(SvTick(0), PhysTime(0)).unwrap();
    assert!(
        matches!(b.negotiate(None,0).unwrap(),Certification::Clear(p) if p[0].published_seq==1 && p[0].through==PhysTime(u128::MAX))
    );
}

#[test]
fn endpoint_batch_and_pwl_tangent() {
    let mut b = AnalogSolverBridge::new(wave(0, 0, 0.25), 1., 8).unwrap();
    let threshold = |v| Threshold::Absolute { low: v, high: v };
    for (slot, src, v) in [
        (1, "V1 p 0 PWL(0 1 1 0)", 0.75),
        (2, "V1 p 0 PWL(0 0 .25 .25 .5 0)", 0.25),
    ] {
        let c = parse_netlist(src).unwrap();
        let g = cross(Node(0), threshold(v), slot, slot, handle(slot));
        b.add_group(Simulator::new(c, fixed(0.25), vec![g], false).unwrap())
            .unwrap();
    }
    let upper = PhysTime::from_sec(0.49, 1.).unwrap();
    let Certification::Earliest(events) = b.certify(PhysTime(0), upper, 0, &[0, 1, 2]).unwrap()
    else {
        panic!()
    };
    let t = PhysTime::from_sec(0.25, 1.).unwrap();
    assert_eq!(
        (&events[0].drive.value, &events[1].drive.value),
        (&Logic::High.value(), &Logic::Low.value())
    );
    assert_eq!(
        events.iter().map(|e| (e.at, e.slot)).collect::<Vec<_>>(),
        [(t, 0), (t, 1)]
    );
    assert!(matches!(
        b.certify(t, upper, 0, &[0, 1, 2]).unwrap(),
        Certification::Clear(_)
    ));
}

#[test]
fn rollback_preserves_close_edges_and_pending_dwell() {
    fn run(rollback: bool) -> Vec<(u32, PhysTime, AmsValue)> {
        let mut builder = CircuitBuilder::new();
        let p = builder.node("p");
        let load = builder.node("load");
        builder.voltage(p, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.), (2., 0.)]));
        builder.resistor(load, GROUND, 20.);
        builder.l2e(SsL2e::new(p, load, GROUND, 50., Coupling::Pin4));
        let c = builder.build().unwrap();
        let guards = [(0.25, 0.), (0.249, 0.002)]
            .into_iter()
            .enumerate()
            .map(|(i, (v, tx))| {
                let mut g = cross(
                    Node(0),
                    Threshold::Absolute { low: v, high: v },
                    0,
                    i as u32,
                    handle(i as u32),
                );
                g.tx = tx;
                g
            })
            .collect();
        let s = Simulator::new(c, fixed(0.128), guards, false).unwrap();
        let mut b = AnalogSolverBridge::new(s, 1., 4).unwrap();
        let mut phi = PhysTime(0);
        b.bind_input(9, 0).unwrap();
        let limit = PhysTime::from_sec(1.99, 1.).unwrap();
        let mut log = vec![];
        while let Certification::Earliest(events) = b.certify(phi, limit, 0, &[0]).unwrap() {
            phi = events[0].at;
            for e in events {
                log.push((e.slot, e.at, e.drive.value));
            }
            if rollback {
                b.certify(phi, limit, 0, &[99]).unwrap();
                b.invalidate(0, &[99]).unwrap();
            }
            if log.len() == 1 {
                assert!(b.settle(phi, 0, &[stimulus(9)]).unwrap().is_empty());
            }
            b.seal(SvTick(0), phi).unwrap();
        }
        log
    }
    let reference = run(false);
    assert_eq!(reference.len(), 4);
    for ((slot, t, value), (id, seconds, logic)) in reference.iter().zip([
        (0, 0.25, Logic::High),
        (1, 0.251, Logic::High),
        (0, 1.75, Logic::Low),
        (1, 1.753, Logic::Low),
    ]) {
        assert_eq!((*slot, value), (id, &logic.value()));
        assert!((t.diff_sec(PhysTime(0), 1.) - seconds).abs() < 1e-14);
    }
    assert_eq!(run(true), reference);
}

#[test]
fn quiet_ring_and_one_fixed_point_lsb_at_ten_microseconds() {
    fn run(capacity: usize, rewind: bool) -> (u64, u64) {
        let mut builder = CircuitBuilder::new();
        let pad = builder.node("pad");
        let dd = builder.node("dd");
        builder.voltage(dd, GROUND, Source::Pwl(vec![(0., 1.), (1e-5, 1.)]));
        builder.resistor(pad, GROUND, 1.);
        builder.l2e(SsL2e::new(dd, pad, GROUND, 50., Coupling::Pin4));
        let g = cross(
            pad,
            Threshold::Absolute { low: 2., high: 2. },
            0,
            0,
            handle(0),
        );
        let sim = Simulator::new(builder.build().unwrap(), fixed(2e-9), vec![g], false).unwrap();
        let tick = 1e-12;
        let mut b = AnalogSolverBridge::new(sim, tick, capacity).unwrap();
        b.bind_input(0, 0).unwrap();
        let t = PhysTime::from_sec(1e-5, tick).unwrap();
        b.certify(PhysTime(0), t, 0, &[0]).unwrap();
        assert_eq!(b.simulator().time, 1e-5);
        let t1 = PhysTime(t.0 + 1);
        assert_eq!(
            t.diff_sec(PhysTime(0), tick),
            t1.diff_sec(PhysTime(0), tick)
        );
        assert!(matches!(
            b.certify(PhysTime(0), t1, 0, &[0]).unwrap(),
            Certification::Clear(_)
        ));
        println!(
            "quiet span capacity={capacity} slots={} steps={}",
            b.history_len(),
            b.simulator().stats.accepted
        );
        assert!(b.simulator().stats.accepted > 4096);
        assert!(b.history_len() <= capacity);
        assert_eq!(b.pinned_time(), PhysTime(0));
        if rewind {
            b.invalidate(0, &[0]).unwrap();
            assert_eq!(b.simulator().time, 0.);
        }
        b.seal(SvTick(0), t).unwrap();
        b.settle(t1, 1, &[stimulus(0)]).unwrap();
        b.seal(SvTick(0), t1).unwrap();
        assert!(b.voltage_at(t1, pad).unwrap() > 0.);
        (b.committed_trajectory_hash(), b.event_hash())
    }
    assert_eq!(run(32, true), run(64, false));
}

#[test]
fn committed_hashes_across_speculation_and_recorded_inputs() {
    type Trace = Vec<(u64, u64)>;
    fn run(depth: u64, invalidate: bool, replay: Option<&[bool]>) -> (Trace, Vec<bool>) {
        let mut c = CircuitBuilder::new();
        let dd = c.node("dd");
        let pad = c.node("pad");
        c.voltage(dd, GROUND, Source::Dc(1.));
        c.capacitor(pad, GROUND, 0.02);
        let mut d = SsL2e::new(dd, pad, GROUND, 50., Coupling::Pin4);
        d.drive(0., Logic::Low, 6, 6);
        c.l2e(d);
        let g = cross(
            pad,
            Threshold::Absolute {
                low: 0.38,
                high: 0.62,
            },
            0,
            0,
            handle(0),
        );
        let cfg = Config {
            adaptive: true,
            initial_step: 0.137,
            max_step: 0.31,
            rtol: 1e-5,
            ..Config::default()
        };
        let mut b = AnalogSolverBridge::new(
            Simulator::new(c.build().unwrap(), cfg, vec![g], false).unwrap(),
            1.,
            32,
        )
        .unwrap();
        b.bind_input(0, 0).unwrap();
        let (mut trace, mut record) = (vec![], vec![]);
        let mut level = false;
        let mut driven = false;
        let mut generation = 0;
        for k in 0..8 {
            let tick = SvTick(k);
            let mut phi = PhysTime::at(tick);
            for event in b.open(tick).unwrap() {
                level = event.drive.value == AmsValue::scalar_1();
            }
            let input = replay.map_or(if k % 2 == 0 { !level } else { driven }, |v| v[k as usize]);
            record.push(input);
            if depth > 0 {
                // An independent producer's lookahead leaves the feedback
                // producer's edges queued for ordinary in-slot delivery.
                let end = PhysTime::at(SvTick(k + depth));
                b.negotiate(Some(SvTick(k + depth)), generation).unwrap();
                b.certify(phi, end, generation, &[99]).unwrap();
                if invalidate {
                    b.invalidate(generation, &[0]).unwrap();
                }
            }
            if input != driven {
                generation += 1;
                let mut change = stimulus(0);
                change.value = if input { Logic::High } else { Logic::Low }.value();
                b.settle(phi, generation, &[change]).unwrap();
                driven = input;
            }
            let end = PhysTime::slot_upper_bound(tick).unwrap();
            while let Certification::Earliest(events) =
                b.certify(phi, end, generation, &[0]).unwrap()
            {
                phi = events[0].at;
                for e in events {
                    level = e.drive.value == AmsValue::scalar_1();
                }
            }
            if depth > 0 && !invalidate {
                b.certify(phi, PhysTime::at(SvTick(k + depth)), generation, &[99])
                    .unwrap();
                let accepted = b.simulator().stats.accepted;
                b.seal(tick, phi).unwrap();
                assert_eq!(accepted, b.simulator().stats.accepted);
                assert!(b.simulator().time >= (k + depth) as f64);
            } else {
                b.seal(tick, phi).unwrap();
            }
            trace.push((b.committed_trajectory_hash(), b.event_hash()));
        }
        (trace, record)
    }
    let (baseline, inputs) = run(0, false, None);
    assert!(inputs.windows(2).any(|w| w[0] != w[1]));
    assert_ne!(baseline.last().unwrap().1, FNV_OFFSET);
    for depth in [1, 8, 64] {
        for invalidate in [false, true] {
            for replay in [None, Some(inputs.as_slice())] {
                let (trace, record) = run(depth, invalidate, replay);
                assert_eq!(trace, baseline);
                assert_eq!(record, inputs);
            }
        }
        let (trajectory, events) = baseline.last().unwrap();
        println!("depth={depth} committed={trajectory:016x} events={events:016x}");
    }
}

#[test]
fn failed_fixed_point_step_leaves_live_time_at_its_checkpoint() {
    let s = Simulator::new(
        parse_netlist("V1 p 0 1").unwrap(),
        fixed(1e-21),
        vec![],
        false,
    )
    .unwrap();
    let mut b = AnalogSolverBridge::new(s, 1., 2).unwrap();
    let hash = b.simulator().trajectory_hash;
    assert!(b.certify(PhysTime(0), PhysTime(1), 0, &[1]).is_err());
    assert_eq!(b.simulator().time, 0.);
    assert_eq!(b.simulator().trajectory_hash, hash);
    assert_eq!(b.history_len(), 1);
}

#[test]
fn small_residual_and_no_pending_work_prove_quiescence() {
    let c = parse_netlist("C1 p 0 1\nR1 p 0 1e16\n.ic V(p)=1").unwrap();
    let g = cross(
        Node(0),
        Threshold::Absolute { low: 2., high: 2. },
        0,
        0,
        handle(0),
    );
    let mut b =
        AnalogSolverBridge::new(Simulator::new(c, fixed(1.), vec![g], false).unwrap(), 1., 4)
            .unwrap();
    assert!(matches!(
        b.negotiate(None, 0).unwrap(),
        Certification::Clear(_)
    ));
    assert_eq!(b.simulator().stats.accepted, 0);
}

#[test]
fn multiple_inputs_before_seal_reconstruct_from_the_pinned_mesh() {
    let mut b = AnalogSolverBridge::new(controlled(0), 1., 2).unwrap();
    b.bind_input(0, 0).unwrap();
    let p = Node(1);
    let at = |v| PhysTime::from_sec(v, 1.).unwrap();
    let mut low = stimulus(0);
    low.value = AmsValue::scalar_0();
    for (t, input) in [(0.18, stimulus(0)), (0.34, low), (0.49, stimulus(0))] {
        b.settle(at(t), 0, &[input]).unwrap();
    }
    for (t, v) in [(0.21, 1.), (0.37, 0.), (0.49, 1.)] {
        assert!((b.voltage_at(at(t), p).unwrap() - v).abs() < 1e-12);
    }
    b.seal(SvTick(0), at(0.49)).unwrap();
}

#[test]
fn physical_input_at_a_published_pwl_corner_keeps_guard_state() {
    for with_transition in [false, true] {
        let mut c = CircuitBuilder::new();
        let p = c.node("p");
        let load = c.node("load");
        c.voltage(
            p,
            GROUND,
            Source::Pwl(vec![(0., 0.), (0.25, 0.25), (1., 1.)]),
        );
        c.resistor(load, GROUND, 50.);
        c.l2e(SsL2e::new(p, load, GROUND, 50., Coupling::Pin4));
        let mut guard = cross(
            p,
            Threshold::Absolute {
                low: 0.25,
                high: 0.25,
            },
            0,
            0,
            handle(0),
        );
        let out = if with_transition {
            let out = c.node("out");
            let id = c
                .transition_voltage(out, GROUND, 0., 0.05, 0.2, 0.1)
                .unwrap();
            guard = guard.vams_event(vams::EventKind::Rising, 0.).unwrap();
            guard.drive_transition(id, 1.).unwrap();
            Some(out)
        } else {
            None
        };
        let s = Simulator::new(c.build().unwrap(), fixed(0.25), vec![guard], false).unwrap();
        let mut b = AnalogSolverBridge::new(s, 1., 4).unwrap();
        b.bind_input(9, 0).unwrap();
        let end = PhysTime::from_sec(0.49, 1.).unwrap();
        let Certification::Earliest(e) = b.certify(PhysTime(0), end, 0, &[0]).unwrap() else {
            panic!()
        };
        let phi = e[0].at;
        assert_eq!(phi, PhysTime::from_sec(0.25, 1.).unwrap());
        b.invalidate(1, &[9]).unwrap();
        assert!(b.settle(phi, 1, &[stimulus(9)]).unwrap().is_empty());
        assert_eq!(b.simulator().guards[0].state(), Logic::High);
        assert!(matches!(
            b.certify(phi, end, 1, &[0]).unwrap(),
            Certification::Clear(_)
        ));
        if let Some(out) = out {
            let sample = PhysTime::from_sec(0.4, 1.).unwrap();
            assert!((b.voltage_at(sample, out).unwrap() - 0.5).abs() < 1e-9);
        }
    }
}

fn loaded_pad_bank(count: usize) -> AnalogSolverBridge {
    let mut circuit = CircuitBuilder::new();
    let dd = circuit.node("vdd");
    circuit.voltage(dd, GROUND, Source::Dc(1.));
    for bit in 0..count {
        let pad = circuit.node(&format!("pad{bit}"));
        circuit.resistor(dd, pad, 100.);
        circuit.resistor(pad, GROUND, 100.);
        circuit.l2e(SsL2e::new(dd, pad, GROUND, 50., Coupling::Pin4));
    }
    AnalogSolverBridge::new(
        Simulator::new(circuit.build().unwrap(), fixed(0.25), vec![], false).unwrap(),
        1.,
        8,
    )
    .unwrap()
}

#[test]
fn signed_host_strengths_drive_loaded_pad_and_rail_currents() -> Result<()> {
    let mut bridge = loaded_pad_bank(1);
    bridge.bind_input(17, 0)?;
    for (logic, interval, conductances) in [
        (Logic::Low, (-6, -6), [0., 1. / 50.]),
        (Logic::Low, (-7, -7), [0., 7. / 300.]),
        (Logic::High, (6, 6), [1. / 50., 0.]),
        (Logic::High, (7, 7), [7. / 300., 0.]),
        (Logic::X, (-6, 6), [0., 1e-12]),
        (Logic::Z, (0, 0), [0., 1e-12]),
        (Logic::Low, (6, 6), [0., 1. / 50.]),
    ] {
        bridge.settle(
            PhysTime(0),
            0,
            &[BoundaryChange {
                slot: 17,
                value: logic.value(),
                strength: vec![interval],
                forced_bits: vec![],
            }],
        )?;
        let sim = bridge.simulator();
        let driver = sim.circuit.driver(0);
        assert_eq!(driver.conductances(0.), conductances);
        let [gp, gn] = conductances;
        let pad = (0.01 + gp) / (0.02 + gp + gn);
        assert!((sim.voltage(driver.pad) - pad).abs() < 1e-15);
        let [supply, _, ret] = driver.currents(0., &sim.x);
        assert!((supply - gp * (1. - pad)).abs() < 1e-17);
        assert!((ret + gn * pad).abs() < 1e-17);
        // The ideal supply also carries the 100-ohm pull-up load.
        assert!((sim.x[1] + (0.01 + gp) * (1. - pad)).abs() < 1e-17);
        println!("{logic:?} {interval:?} G={conductances:?} pad={pad:.12} V supply={supply:.12} A return={ret:.12} A");
    }
    Ok(())
}

#[test]
fn packed_ten_bit_drive_matches_scalar_slots_and_validates_before_jump() -> Result<()> {
    let mut bus = loaded_pad_bank(10);
    let mut scalar = loaded_pad_bank(10);
    for bit in 0..10 {
        bus.bind_bus_input(23, bit, bit as usize)?;
        scalar.bind_input(bit, bit as usize)?;
    }
    let mut packed = BoundaryChange {
        slot: 23,
        value: AmsValue::Logic {
            width: 10,
            val: vec![0b10_0110_1010],
            xz: vec![0b11_0000_0000],
        },
        strength: vec![
            (-6, -6),
            (7, 7),
            (-7, -7),
            (3, 3),
            (-2, -2),
            (6, 6),
            (5, 5),
            (-4, -4),
            (-6, 6),
            (0, 0),
        ],
        forced_bits: vec![],
    };
    let scalars: Vec<_> = (0..10)
        .map(|bit| {
            let val = (0b10_0110_1010 >> bit) & 1;
            let xz = (0b11_0000_0000 >> bit) & 1;
            BoundaryChange {
                slot: bit,
                value: AmsValue::Logic {
                    width: 1,
                    val: vec![val],
                    xz: vec![xz],
                },
                strength: vec![packed.strength[bit as usize]],
                forced_bits: vec![],
            }
        })
        .collect();
    bus.settle(PhysTime(0), 0, std::slice::from_ref(&packed))?;
    scalar.settle(PhysTime(0), 0, &scalars)?;
    assert_eq!(bus.metrics().d2a_changes, 1);
    assert_eq!(scalar.metrics().d2a_changes, 10);
    assert_eq!(bus.simulator().x, scalar.simulator().x);
    for bit in 0..10 {
        assert_eq!(
            bus.simulator().circuit.driver(bit).conductances(0.),
            scalar.simulator().circuit.driver(bit).conductances(0.)
        );
    }
    // A truncated plane or missing bound bit must reject the entire batch.
    let expected = bus.simulator().trajectory_hash;
    packed.value = AmsValue::from_u64(9, 0);
    assert!(bus
        .settle(PhysTime(0), 1, std::slice::from_ref(&packed))
        .is_err());
    bus.bind_group_bus_input(0, 31, 65, 0)?;
    packed.slot = 31;
    packed.value = AmsValue::Logic {
        width: 66,
        val: vec![0],
        xz: vec![0],
    };
    assert!(bus
        .settle(PhysTime(0), 1, std::slice::from_ref(&packed))
        .is_err());
    assert_eq!(bus.simulator().trajectory_hash, expected);
    packed.value = AmsValue::Logic {
        width: 66,
        val: vec![0, 2],
        xz: vec![0, 0],
    };
    packed.strength.resize(66, (0, 0));
    packed.strength[65] = (7, 7);
    bus.settle(PhysTime(0), 1, &[packed])?;
    assert_eq!(
        bus.simulator().circuit.driver(0).conductances(0.),
        [7. / 300., 0.]
    );
    Ok(())
}

#[test]
fn sub_femtoamp_capacitive_ramp_crosses_in_two_seconds() -> Result<()> {
    let mut circuit = CircuitBuilder::new();
    let pad = circuit.node("pad");
    circuit.capacitor(pad, GROUND, 1e-12);
    circuit.current(GROUND, pad, Source::Dc(5e-16));
    let guard = cross(
        pad,
        Threshold::Absolute {
            low: 1e-3,
            high: 1e-3,
        },
        5,
        0,
        handle(0),
    );
    let mut bridge = AnalogSolverBridge::new(
        Simulator::new(circuit.build()?, fixed(0.25), vec![guard], false)?,
        1.,
        16,
    )?;
    let Certification::Earliest(peek) = bridge.negotiate(None, 0)? else {
        panic!("lost capacitive ramp");
    };
    let crossing = peek[0].at.diff_sec(PhysTime(0), 1.);
    assert!((crossing - 2.).abs() < 1e-13);
    assert_eq!(peek[0].drive.value, AmsValue::scalar_1());
    assert_eq!(
        bridge.certify(PhysTime(0), PhysTime(u128::MAX), 0, &[5])?,
        Certification::Earliest(peek)
    );
    println!("1 pF + 0.5 fA crosses +1 mV at {crossing:.15} s");
    Ok(())
}
