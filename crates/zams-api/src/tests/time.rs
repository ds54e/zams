use crate::*;

/// Verilog-AMS 2023 §7.3.6 assigns half ticks to the later slot.
#[test]
fn round_half_up() {
    for (sec, tick) in [(0.0, 0), (4.6e-9, 5), (5.2e-9, 5), (5.4e-9, 5), (5.5e-9, 6)] {
        assert_eq!(
            PhysTime::from_sec(sec, 1e-9).unwrap().tick_rn(),
            Ok(SvTick(tick))
        );
    }
    for k in [0, 5, 1 << 53, u64::MAX] {
        let k = SvTick(k);
        let lower = PhysTime::slot_lower_bound(k);
        let upper = PhysTime::slot_upper_bound(k).unwrap();
        assert_eq!(lower.tick_rn(), Ok(k));
        assert_eq!(upper.0, PhysTime::at(k).0 + HALF_TICK);
        assert_eq!(PhysTime(upper.0 - 1).tick_rn(), Ok(k));
        assert_eq!(upper.tick_rn().ok(), k.0.checked_add(1).map(SvTick));
    }
    assert_eq!(PhysTime::slot_lower_bound(SvTick(0)), PhysTime(0));
    assert!(PhysTime(u128::MAX).tick_rn().is_err());
}

#[test]
fn clock_edges_preserve_rational_tick_boundaries() {
    let edge = |hz| PhysTime::from_clock_edge(1, hz, 100e-15).unwrap();
    let half = PhysTime::slot_upper_bound(SvTick(12)).unwrap();
    assert_eq!(edge(800e9), half);
    assert_eq!(edge(800e9).tick_rn(), Ok(SvTick(13)));
    assert!(edge(800e9 + 1.) < half);
    assert!(edge(800e9 - 1.) > half);
    assert_eq!(edge(39_062.5), PhysTime::at(SvTick(256_000_000)));
    assert!(PhysTime::from_clock_edge(1, f64::MIN_POSITIVE, 1.).is_err());
    // Accumulate the cell index before division, including beyond 2^53.
    assert_eq!(
        PhysTime::from_clock_edge(3, 6., 1.),
        Ok(PhysTime(HALF_TICK))
    );
    assert_eq!(
        PhysTime::from_clock_edge(u64::MAX, 2., 1.),
        Ok(PhysTime(u128::from(u64::MAX) * HALF_TICK))
    );
    assert!(PhysTime::from_clock_edge(u64::MAX, 1., 0.5).is_err());
    assert!(PhysTime::from_clock_edge(1, 0., 1.).is_err());
}

#[test]
fn wire_femtoseconds_are_exact_and_checked() {
    for quantum in [1, 10, 100, 1000] {
        let last = u64::MAX / quantum;
        assert_eq!(SvTick(0).femtoseconds(quantum), Ok(0));
        assert_eq!(SvTick(last).femtoseconds(quantum), Ok(last * quantum));
        if quantum > 1 {
            assert!(SvTick(last + 1).femtoseconds(quantum).is_err());
        }
    }
    assert!(SvTick(0).femtoseconds(0).is_err());
}

#[test]
fn convenience_conversion_validates_its_range() {
    for (sec, tick) in [
        (-1., 1.),
        (1., 0.),
        (0., -1.),
        (f64::NAN, 1.),
        (1., f64::NAN),
        (f64::INFINITY, 1.),
        (1., f64::INFINITY),
        (ONE_TICK as f64, 1.),
        (f64::MAX, f64::MIN_POSITIVE),
    ] {
        assert!(PhysTime::from_sec(sec, tick).is_err());
    }
    assert_eq!(PhysTime::from_sec(1.5, 3.), Ok(PhysTime(HALF_TICK)));
}

#[test]
fn signed_differences_preserve_subtick_offsets_across_the_entire_range() {
    for tick in [0, 1 << 53, (1 << 63) - 1, u64::MAX - 1] {
        let before = PhysTime::from_tick_and_frac(tick, 15 << 60);
        let after = PhysTime::from_tick_and_frac(tick + 1, 1 << 60);
        assert!((after.diff_sec(before, 1e-9) - 0.125e-9).abs() <= 1e-15);
        assert!((before.diff_sec(after, 1e-9) + 0.125e-9).abs() <= 1e-15);
    }
    assert_eq!(
        PhysTime(u128::MAX).diff_sec(PhysTime(0), 1.),
        ONE_TICK as f64
    );
    assert_eq!(
        PhysTime(0).diff_sec(PhysTime(u128::MAX), 1.),
        -(ONE_TICK as f64)
    );
}

#[test]
fn receiver_deadline_at_large_femtosecond_offset() {
    let deadline = PhysTime::from_sec(10e-6 + 10e-12, 1e-15).unwrap();
    let expected = PhysTime::at(SvTick(10_000_010_000));
    for origin in [PhysTime(0), PhysTime::at(SvTick(1 << 54))] {
        let at = PhysTime(origin.0 + deadline.0);
        assert_eq!(at.receiver_deadline(origin).0, origin.0 + expected.0);
    }
}

#[test]
fn receiver_deadlines_round_only_within_conversion_error() {
    for tick in [1e-9, 1e-12, 1e-13, 1e-14, 1e-15, 0.3] {
        let deadline = |sec| {
            PhysTime::from_sec(sec, tick)
                .unwrap()
                .receiver_deadline(PhysTime(0))
        };
        for (a, b) in [(3, 2), (12, 6), (13, 7), (120, 81)] {
            let seconds = a as f64 * tick + b as f64 * tick;
            let exact = PhysTime::at(SvTick(a + b));
            assert_eq!(deadline(seconds), exact);
            assert!(deadline(seconds + 1e-8 * tick) > exact);
            assert!(deadline(seconds - 1e-8 * tick) < exact);
        }
    }
    let epoch = PhysTime::from_tick_and_frac(1 << 54, 1 << 63);
    let at = PhysTime(epoch.0 + PhysTime::from_sec(3e-12 + 1.5e-12, 1e-12).unwrap().0);
    assert_eq!(
        at.receiver_deadline(epoch),
        PhysTime::at(SvTick((1 << 54) + 5))
    );
    let large = PhysTime::from_tick_and_frac(1 << 50, 1 << 62);
    assert_eq!(large.receiver_deadline(PhysTime(0)), large);
    let exact = PhysTime(ONE_TICK + 1);
    assert_eq!(exact.receiver_deadline(PhysTime(1)), exact);
}
