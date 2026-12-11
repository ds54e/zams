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
