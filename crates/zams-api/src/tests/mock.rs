use crate::*;

fn event(at: PhysTime, part: u32, slot: u32, seq: u64, generation: u64) -> AmsBoundaryEvent {
    AmsBoundaryEvent {
        at,
        part,
        slot,
        seq,
        generation,
        driver: AmsDriverHandle {
            net: AmsSignalId(slot as usize),
            ordinal: part,
        },
        drive: AmsDrive {
            value: AmsValue::Real(f64::from_bits(seq)),
            s0: 2,
            s1: 3,
        },
    }
}

#[test]
fn same_tick_crossings_settle_and_seal_in_order() {
    let mut m = MockScriptedAmsBridge::new();
    let k = SvTick(5);
    let start = PhysTime::at(k);
    let first = PhysTime::from_sec(5.2e-9, 1e-9).unwrap();
    let second = PhysTime::from_sec(5.4e-9, 1e-9).unwrap();
    let upper = PhysTime::slot_upper_bound(k).unwrap();
    let a = event(first, 7, 0, 1, 4);
    let b = event(second, 7, 0, 2, 4);
    let change = BoundaryChange {
        slot: 0,
        value: AmsValue::scalar_z(),
        strength: vec![(2, 3)],
        forced_bits: vec![1],
    };
    let proof = Proof {
        producer: 7,
        generation: 4,
        through: upper,
        published_seq: 2,
    };
    let clear = Certification::Clear(vec![proof]);
    m.queue_certify(Certification::Earliest(vec![a.clone()]));
    m.queue_certify(Certification::Earliest(vec![b.clone()]));
    m.queue_certify(clear.clone());
    assert!(m.open(k).unwrap().is_empty());
    assert!(m.settle(start, 4, &[]).unwrap().is_empty());
    assert_eq!(
        m.certify(start, upper, 4, &[7]).unwrap(),
        Certification::Earliest(vec![a])
    );
    assert!(m
        .settle(first, 4, std::slice::from_ref(&change))
        .unwrap()
        .is_empty());
    assert_eq!(
        m.certify(first, upper, 4, &[7]).unwrap(),
        Certification::Earliest(vec![b])
    );
    assert_eq!(m.certify(second, upper, 4, &[7]).unwrap(), clear);
    m.seal(k, second).unwrap();

    let digital = Some(SvTick(12));
    let wake = event(PhysTime::at(SvTick(9)), 7, 1, 3, 4);
    m.queue_negotiate(Certification::Earliest(vec![wake.clone()]));
    m.queue_negotiate(clear.clone());
    assert_eq!(
        m.negotiate(digital, 4).unwrap(),
        Certification::Earliest(vec![wake])
    );
    assert_eq!(m.negotiate(None, 4).unwrap(), clear);

    use BridgeTraceEvent::*;
    assert_eq!(
        m.trace,
        [
            Open { k },
            Settle {
                phi: start,
                generation: 4,
                changes: vec![]
            },
            Certify {
                phi: start,
                upper,
                generation: 4,
                producers: vec![7]
            },
            Settle {
                phi: first,
                generation: 4,
                changes: vec![change]
            },
            Certify {
                phi: first,
                upper,
                generation: 4,
                producers: vec![7]
            },
            Certify {
                phi: second,
                upper,
                generation: 4,
                producers: vec![7]
            },
            Seal { k, phi: second },
            Negotiate {
                digital,
                generation: 4
            },
            Negotiate {
                digital: None,
                generation: 4
            },
        ]
    );
}

#[test]
fn reactive_disable_retracts_speculation_from_every_response_queue() {
    let mut m = MockScriptedAmsBridge::new();
    let at = PhysTime::at(SvTick(5));
    let old = event(at, 0, 0, 1, 1);
    let disabled = event(at, 0, 1, 2, 2);
    let live = event(at, 0, 2, 3, 2);
    let recomputed = event(at, 0, 1, 4, 3);
    let mixed = vec![disabled.clone(), live.clone(), old.clone()];
    m.queue_open(mixed.clone());
    m.queue_settle(mixed.clone());
    m.queue_certify(Certification::Earliest(vec![old.clone(), disabled]));
    m.queue_certify(Certification::Clear(vec![]));
    m.queue_negotiate(Certification::Earliest(vec![old]));
    m.queue_negotiate(Certification::Earliest(vec![recomputed.clone()]));
    m.invalidate(2, &[1]).unwrap();
    assert_eq!(
        m.trace,
        [BridgeTraceEvent::Invalidate {
            generation: 2,
            changed_slots: vec![1]
        }]
    );
    assert_eq!(m.open(SvTick(5)).unwrap(), std::slice::from_ref(&live));
    assert_eq!(m.settle(at, 2, &[]).unwrap(), [live]);
    assert_eq!(
        m.certify(at, at, 2, &[]).unwrap(),
        Certification::Clear(vec![])
    );
    m.seal(SvTick(5), at).unwrap();
    assert_eq!(
        m.negotiate(None, 3).unwrap(),
        Certification::Earliest(vec![recomputed])
    );
}

fn rejected<T>(r: Result<T, AmsError>) {
    assert!(matches!(r, Err(AmsError::ProtocolViolation(_))));
}

#[test]
fn invalid_calls_do_not_consume_responses_or_rewind_state() {
    let mut m = MockScriptedAmsBridge::new();
    let k = SvTick(5);
    let phi = PhysTime::at(k);
    let earlier = PhysTime(phi.0 - 1);
    let upper = PhysTime::slot_upper_bound(k).unwrap();
    rejected(m.settle(phi, 1, &[]));
    m.open(k).unwrap();
    rejected(m.open(k));
    rejected(m.seal(k, phi));
    m.settle(phi, 8, &[]).unwrap();
    rejected(m.settle(earlier, 9, &[]));
    rejected(m.certify(earlier, upper, 9, &[]));
    rejected(m.settle(phi, 7, &[]));
    rejected(m.invalidate(7, &[]));
    rejected(m.negotiate(None, 7));
    m.queue_certify(Certification::Pending);
    rejected(m.certify(phi, upper, 7, &[]));
    assert_eq!(
        m.certify(phi, upper, 8, &[]).unwrap(),
        Certification::Pending
    );
    rejected(m.seal(k, phi));
    m.queue_certify(Certification::Clear(vec![]));
    m.certify(phi, upper, 8, &[]).unwrap();
    rejected(m.seal(k, earlier));
    rejected(m.seal(SvTick(6), phi));
    m.invalidate(9, &[1]).unwrap();
    rejected(m.seal(k, phi));
    m.queue_certify(Certification::Clear(vec![]));
    m.certify(phi, upper, 9, &[]).unwrap();
    m.seal(k, phi).unwrap();
    rejected(m.seal(k, phi));
    rejected(m.open(k));
    rejected(m.open(SvTick(4)));
    m.open(SvTick(6)).unwrap();
    rejected(m.seal(SvTick(6), PhysTime::at(SvTick(6))));
}

#[test]
fn permuted_batches_preserve_keys_and_payload_bits() {
    let t = PhysTime::at(SvTick(3));
    let expected = vec![
        event(t, 0, 1, 9, 4),
        event(t, 0, 1, 10, 2),
        event(t, 0, 2, 0, 1),
        event(t, 1, 0, 1, 9),
        event(PhysTime(t.0 + 1), 0, 0, 0, 2),
    ];
    for seed in 0..100 {
        let result = permute_and_canonicalize(expected.clone(), seed);
        // Event Eq compares identity. Check all payload fields separately.
        assert_eq!(result, expected);
        for (a, b) in result.iter().zip(&expected) {
            assert_eq!(
                (a.generation, a.driver, &a.drive),
                (b.generation, b.driver, &b.drive)
            );
        }
    }
    let reverse: Vec<_> = expected.iter().rev().cloned().collect();
    let mut m = MockScriptedAmsBridge::new();
    m.queue_open(reverse.clone());
    m.queue_settle(reverse.clone());
    m.queue_certify(Certification::Earliest(reverse.clone()));
    m.queue_negotiate(Certification::Earliest(reverse));
    assert_eq!(m.open(SvTick(3)).unwrap(), expected);
    assert_eq!(m.settle(t, 0, &[]).unwrap(), expected);
    assert_eq!(
        m.certify(t, PhysTime(t.0 + 2), 0, &[]).unwrap(),
        Certification::Earliest(expected.clone())
    );
    assert_eq!(
        m.negotiate(None, 0).unwrap(),
        Certification::Earliest(expected)
    );
}

#[test]
fn logic_width_and_real_equality_preserve_representation() {
    assert_eq!(AmsValue::from_u64(1, 4), AmsValue::scalar_0());
    assert_eq!(AmsValue::from_u64(1, 5), AmsValue::scalar_1());
    assert_ne!(AmsValue::scalar_z(), AmsValue::scalar_x());
    assert_eq!(
        AmsValue::from_u64(0, 1),
        AmsValue::Logic {
            width: 0,
            val: vec![],
            xz: vec![]
        }
    );
    assert_eq!(
        AmsValue::from_u64(65, u64::MAX),
        AmsValue::Logic {
            width: 65,
            val: vec![u64::MAX, 0],
            xz: vec![0, 0]
        }
    );
    let nan = f64::from_bits(f64::NAN.to_bits() | 1);
    assert_eq!(AmsValue::Real(nan), AmsValue::Real(nan));
    assert_ne!(AmsValue::Real(nan), AmsValue::Real(f64::NAN));
    assert_ne!(AmsValue::Real(0.), AmsValue::Real(-0.));
    assert_eq!(
        AmsValue::Norton { g: -0.0, j: 0.0 },
        AmsValue::Norton { g: 0.0, j: -0.0 }
    );
    let AmsValue::Norton { g, j } = AmsValue::norton(-0.0, -0.0) else {
        unreachable!()
    };
    assert_eq!((g.to_bits(), j.to_bits()), (0, 0));
    assert_eq!(
        AmsValue::canonical_f64_bits(-0.0),
        AmsValue::canonical_f64_bits(0.0)
    );
    assert_ne!(
        AmsValue::Norton { g: 1e-3, j: 5e-4 },
        AmsValue::Norton { g: 1e-3, j: 6e-4 }
    );
    assert_ne!(AmsValue::Norton { g: 0.0, j: 0.0 }, AmsValue::Real(0.0));
}

#[test]
fn disabling_comparator_after_first_crossing_suppresses_second_crossing() {
    let mut m = MockScriptedAmsBridge::new();
    let k = SvTick(5);
    let phi = PhysTime::at(k);
    let upper = PhysTime::slot_upper_bound(k).unwrap();
    let first = event(PhysTime::from_sec(5.2e-9, 1e-9).unwrap(), 1, 7, 1, 1);
    let second = event(PhysTime::from_sec(5.4e-9, 1e-9).unwrap(), 1, 7, 2, 1);
    m.queue_certify(Certification::Earliest(vec![first.clone()]));
    m.queue_certify(Certification::Earliest(vec![second]));
    for generation in [1, 2] {
        m.queue_certify(Certification::Clear(vec![Proof {
            producer: 1,
            generation,
            through: upper,
            published_seq: 1,
        }]));
    }
    m.open(k).unwrap();
    m.settle(phi, 1, &[]).unwrap();
    let at = first.at;
    assert_eq!(
        m.certify(phi, upper, 1, &[1]).unwrap(),
        Certification::Earliest(vec![first])
    );
    m.invalidate(2, &[7]).unwrap();
    m.settle(
        at,
        2,
        &[BoundaryChange {
            slot: 7,
            value: AmsValue::scalar_0(),
            strength: vec![],
            forced_bits: vec![],
        }],
    )
    .unwrap();
    let Certification::Clear(proofs) = m.certify(at, upper, 2, &[1]).unwrap() else {
        panic!("disabled comparator published a speculative crossing");
    };
    assert_eq!(proofs[0].generation, 2);
    m.seal(k, at).unwrap();
}
