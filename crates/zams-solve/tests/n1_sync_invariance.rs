//! Same initial circuit and ordered inputs, under nine host schedules.
use zams_solve::{api::*, *};

const K0: [u8; 32] = [0x31; 32];

fn change(high: bool) -> BoundaryChange {
    BoundaryChange {
        slot: 7,
        value: if high {
            AmsValue::scalar_1()
        } else {
            AmsValue::scalar_0()
        },
        strength: vec![(-6, 6)],
        forced_bits: vec![0],
    }
}

fn fixture(capacity: usize) -> Result<AnalogSolverBridge> {
    let mut c = CircuitBuilder::new();
    let dd = c.node("vdd");
    let pad = c.node("pad");
    c.voltage(dd, GROUND, Source::Dc(1.));
    c.capacitor(pad, GROUND, 0.02);
    c.l2e(SsL2e::new(dd, pad, GROUND, 50., Coupling::Pin4));
    let guard = cross(
        pad,
        Threshold::Absolute {
            low: 0.38,
            high: 0.62,
        },
        0,
        1,
        AmsDriverHandle {
            net: AmsSignalId(3),
            ordinal: 1,
        },
    );
    let config = Config {
        adaptive: true,
        initial_step: 0.137,
        max_step: 0.31,
        rtol: 1e-5,
        ..Default::default()
    };
    let mut b = AnalogSolverBridge::new(
        Simulator::new(c.build()?, config, vec![guard], false)?,
        1.,
        capacity,
    )?;
    b.bind_input(7, 0)?;
    Ok(b)
}

#[derive(Debug, PartialEq, Eq)]
struct Trace {
    seals: Vec<u64>,
    e2l: Vec<PhysicalPublication>,
    key: PhysKey,
}

fn run(capacity: usize, depth: usize, extra_ticks: bool, recording: bool) -> Result<Trace> {
    let mut b = fixture(capacity)?;
    b.set_speculation_depth(depth);
    if recording {
        b.start_prefix_store(K0)?;
    }
    let mut key = PhysKey::default();
    let mut seals = Vec::new();
    let mut delivered = Vec::new();
    let mut tick = SvTick(0);
    let mut generation = 0;
    let mut pending = 0;
    let mut dummy = 0;
    loop {
        let mut phi = PhysTime::at(tick);
        let opening = b.open(tick)?;
        delivered.extend(opening.iter().map(PhysicalPublication::from));
        let changes = if tick.0 < 16 && tick.0.is_multiple_of(4) {
            vec![change(tick.0.is_multiple_of(8))]
        } else {
            vec![]
        };
        if !changes.is_empty() {
            // Distinct protocol generations for the very same physical stream.
            generation += if extra_ticks { 3 } else { 1 };
            b.invalidate(generation, &[7])?;
        } else if tick.0 % 4 == 2 {
            assert!(opening.is_empty());
            dummy += 1;
        }
        let local = b.settle(phi, generation, &changes)?;
        key.push_batch(phi, &changes);
        delivered.extend(local.iter().map(PhysicalPublication::from));
        let upper = PhysTime::slot_upper_bound(tick)?;
        loop {
            match b.certify(phi, upper, generation, &[0])? {
                Certification::Pending => pending += 1,
                Certification::Earliest(events) => {
                    assert_ne!(tick.0 % 4, 2, "dummy tick overlaps a publication");
                    phi = events[0].at;
                    delivered.extend(events.iter().map(PhysicalPublication::from));
                }
                Certification::Clear(proofs) => {
                    assert_eq!(
                        (proofs[0].through, proofs[0].generation),
                        (upper, generation)
                    );
                    break;
                }
            }
        }
        b.seal(tick, phi)?;
        assert!(b.history_len() <= capacity);
        if tick.0.is_multiple_of(4) {
            seals.push(b.committed_trajectory_hash());
        }
        if tick.0 == 16 {
            break;
        }
        let stride = if extra_ticks { 2 } else { 4 };
        let digital = SvTick((tick.0 / stride + 1) * stride);
        tick = loop {
            match b.negotiate(Some(digital), generation)? {
                Certification::Pending => pending += 1,
                Certification::Earliest(events) => break digital.min(events[0].at.tick_rn()?),
                Certification::Clear(_) => break digital,
            }
        };
    }
    assert_eq!(dummy, if extra_ticks { 4 } else { 0 });
    if depth == 1 {
        assert!(pending > 0);
    }
    assert!(b.metrics().committed_steps > 64);
    assert_eq!(delivered.len(), 4);
    if let Some(store) = b.into_boundary_prefix_store() {
        let mut prefix = PhysKey::default();
        let mut e2l = Vec::new();
        assert_eq!(store.get(&K0, &prefix).unwrap().checkpoints[0].time(), 0.);
        for k in [0, 4, 8, 12] {
            prefix.push_batch(PhysTime::at(SvTick(k)), &[change(k % 8 == 0)]);
            let entry = store.get(&K0, &prefix).expect("missing pinned prefix");
            assert_eq!(entry.checkpoints[0].time(), k as f64);
            e2l.extend_from_slice(&entry.e2l);
        }
        e2l.extend_from_slice(store.trailing_e2l());
        assert_eq!(store.key(), &key);
        assert!(store.get(&[0; 32], &key).is_none());
        assert_eq!(e2l, delivered);
    } else {
        assert!(!recording);
    }
    Ok(Trace {
        seals,
        key,
        e2l: delivered,
    })
}

#[test]
fn nine_schedules_agree_at_every_common_seal() -> Result<()> {
    // Unrecorded control with room for the entire speculative mesh.
    let reference = run(4096, 1, false, false)?;
    for (i, capacity) in [2, 8, 128].into_iter().enumerate() {
        for (j, depth) in [1, 8, 64].into_iter().enumerate() {
            let extra = (i + j) % 2 != 0;
            let trace = run(capacity, depth, extra, true)?;
            println!(
                "capacity={capacity} depth={depth} extra_ticks={extra} committed={:016x}",
                trace.seals.last().unwrap()
            );
            assert_eq!(
                trace, reference,
                "capacity={capacity} depth={depth} extra_ticks={extra}"
            );
        }
    }
    Ok(())
}

#[test]
fn keys_distinguish_order_framing_and_every_input_field() {
    let at = PhysTime(1);
    let key = |changes: &[BoundaryChange]| {
        let mut key = PhysKey::default();
        key.push_batch(at, changes);
        key
    };
    let lo = change(false);
    let hi = change(true);
    let both = key(&[lo.clone(), hi.clone()]);
    assert_ne!(both, key(&[hi.clone(), lo.clone()]));
    let mut split = key(std::slice::from_ref(&lo));
    split.push_batch(at, std::slice::from_ref(&hi));
    assert_ne!(both, split);
    let base = key(std::slice::from_ref(&lo));
    let mut later = PhysKey::default();
    later.push_batch(PhysTime(2), std::slice::from_ref(&lo));
    assert_ne!(later, base);
    let mut empty_poll = base.clone();
    empty_poll.push_batch(PhysTime(100), &[]);
    assert_eq!(base, empty_poll);
    for delta in [
        BoundaryChange {
            slot: 8,
            ..lo.clone()
        },
        BoundaryChange {
            strength: vec![(6, 6)],
            ..lo.clone()
        },
        BoundaryChange {
            forced_bits: vec![1],
            ..lo.clone()
        },
        BoundaryChange {
            value: AmsValue::scalar_x(),
            ..lo.clone()
        },
        BoundaryChange {
            value: AmsValue::from_u64(2, 0),
            ..lo.clone()
        },
        hi,
    ] {
        assert_ne!(key(&[delta]), base);
    }
    let scalar_key = |value| {
        key(&[BoundaryChange {
            value,
            ..lo.clone()
        }])
    };
    assert_ne!(
        scalar_key(AmsValue::Real(0.)),
        scalar_key(AmsValue::Real(-0.))
    );
    assert_ne!(
        scalar_key(AmsValue::Real(0.)),
        scalar_key(AmsValue::norton(0., 0.))
    );
    assert_ne!(
        scalar_key(AmsValue::norton(1., 0.)),
        scalar_key(AmsValue::norton(0., 1.))
    );
    assert_eq!(
        scalar_key(AmsValue::Norton { g: -0., j: 0. }),
        scalar_key(AmsValue::norton(0., 0.))
    );
}

#[test]
fn stored_anchors_resume_after_thinning_and_only_successful_batches_extend_the_key() -> Result<()> {
    let mut b = fixture(2)?;
    let cfg = Config {
        adaptive: false,
        initial_step: 0.25,
        max_step: 0.25,
        ..Config::default()
    };
    b.add_group(Simulator::new(
        parse_netlist("V1 unrelated 0 1")?,
        cfg,
        vec![],
        false,
    )?)?;
    b.start_prefix_store(K0)?;
    let at = PhysTime::from_sec(0.1875, 1.)?;
    let high = change(true);
    let mut key = PhysKey::default();
    b.settle(at, 1, std::slice::from_ref(&high))?;
    key.push_batch(at, std::slice::from_ref(&high));
    // Keep both ring slots pinned while many later mesh points are accepted.
    let end = PhysTime::at(SvTick(3));
    b.certify(at, end, 1, &[99])?;
    let live_hash = b.simulator().trajectory_hash;
    let live_time = b.simulator().time;
    assert!(b.simulator().stats.accepted > 8);
    assert_eq!(b.history_len(), 2);

    let invalid = BoundaryChange {
        slot: 99,
        ..high.clone()
    };
    assert!(b.settle(at, 2, &[change(false), invalid]).is_err());
    let store = b.boundary_prefix_store().unwrap();
    assert_eq!(store.key(), &key);
    let mut other = PhysKey::default();
    other.push_batch(at, &[change(false)]);
    assert!(store.get(&K0, &other).is_none());
    let entry = store.get(&K0, &key).unwrap();
    assert_eq!(entry.checkpoints[0].time(), 0.1875);
    assert_eq!(entry.checkpoints[1].time(), 0.);
    let mut worker = b.simulator().worker_clone(&entry.checkpoints[0])?;
    while worker.time < live_time {
        worker.step(f64::MAX)?;
    }
    assert_eq!(worker.trajectory_hash, live_hash);

    // Changing only force metadata still constitutes a distinct host batch.
    let forced = BoundaryChange {
        forced_bits: vec![1],
        ..high
    };
    b.settle(at, 2, std::slice::from_ref(&forced))?;
    let store = b.boundary_prefix_store().unwrap();
    assert!(store.get(&K0, &key).is_some());
    key.push_batch(at, &[forced]);
    assert_eq!(store.key(), &key);
    assert_eq!(store.get(&K0, &key).unwrap().checkpoints[0].time(), 0.1875);
    Ok(())
}
