//! Unit tests for the v0.34.0 SI mask and compliance verdict machinery.
//!
//! `check::si` is private to the CLI binary, so this file includes it
//! directly through a `#[path]` attribute. Keeping the include here means
//! the integration-test file is the full oracle surface — no other wiring
//! is required to run it.

#[path = "../../src/check/si.rs"]
mod si;

use si::{check_interval, fold_exit, Finding, Interval, Mask, SiBatch, Verdict};

#[test]
fn interval_rejects_non_finite_bounds() {
    assert!(Interval::new(f64::NAN, 1.0).is_err());
    assert!(Interval::new(0.0, f64::INFINITY).is_err());
    assert!(Interval::new(f64::NEG_INFINITY, 0.0).is_err());
}

#[test]
fn interval_rejects_inverted() {
    assert!(Interval::new(1.0, 0.0).is_err());
}

#[test]
fn interval_point_is_zero_width() {
    let i = Interval::point(1.25).unwrap();
    assert_eq!(i.lo, 1.25);
    assert_eq!(i.hi, 1.25);
    assert!(i.contains(1.25));
    assert!(!i.contains(1.25 + f64::EPSILON));
}

#[test]
fn mask_rejects_inverted() {
    assert!(Mask::two_sided(2.0, 1.0).is_err());
    assert!(Mask::two_sided(f64::NAN, 1.0).is_err());
    assert!(Mask::at_least(f64::INFINITY).is_err());
    assert!(Mask::at_most(f64::NAN).is_err());
}

#[test]
fn pass_when_interval_fits_strictly_inside_mask() {
    let m = Mask::two_sided(0.0, 10.0).unwrap();
    let i = Interval::new(3.0, 7.0).unwrap();
    assert_eq!(check_interval(i, m), Verdict::Pass);
    assert_eq!(Verdict::Pass.exit_code(), 0);
}

#[test]
fn fail_when_interval_lies_entirely_above_upper() {
    let m = Mask::at_most(1.0).unwrap();
    let i = Interval::new(2.0, 3.0).unwrap();
    assert_eq!(check_interval(i, m), Verdict::Fail);
    assert_eq!(Verdict::Fail.exit_code(), 1);
}

#[test]
fn fail_when_interval_lies_entirely_below_lower() {
    let m = Mask::at_least(5.0).unwrap();
    let i = Interval::new(0.0, 1.0).unwrap();
    assert_eq!(check_interval(i, m), Verdict::Fail);
}

#[test]
fn inconclusive_when_interval_straddles_upper() {
    let m = Mask::at_most(1.0).unwrap();
    let i = Interval::new(0.5, 1.5).unwrap();
    assert_eq!(check_interval(i, m), Verdict::Inconclusive);
    assert_eq!(Verdict::Inconclusive.exit_code(), 5);
}

#[test]
fn inconclusive_when_interval_straddles_lower() {
    let m = Mask::at_least(1.0).unwrap();
    let i = Interval::new(0.5, 1.5).unwrap();
    assert_eq!(check_interval(i, m), Verdict::Inconclusive);
}

#[test]
fn inconclusive_when_interval_straddles_both_edges() {
    let m = Mask::two_sided(2.0, 4.0).unwrap();
    let i = Interval::new(1.0, 5.0).unwrap();
    assert_eq!(check_interval(i, m), Verdict::Inconclusive);
}

#[test]
fn boundary_touch_is_still_pass() {
    // A zero-width interval sitting exactly on either edge is a confirmed
    // pass: the limit is closed on both sides.
    let m = Mask::two_sided(1.0, 2.0).unwrap();
    assert_eq!(
        check_interval(Interval::point(1.0).unwrap(), m),
        Verdict::Pass
    );
    assert_eq!(
        check_interval(Interval::point(2.0).unwrap(), m),
        Verdict::Pass
    );
}

#[test]
fn unbounded_mask_only_checks_declared_side() {
    let m = Mask::at_most(10.0).unwrap();
    assert_eq!(
        check_interval(Interval::new(-1e300, 5.0).unwrap(), m),
        Verdict::Pass,
    );
    let m = Mask::at_least(-10.0).unwrap();
    assert_eq!(
        check_interval(Interval::new(5.0, 1e300).unwrap(), m),
        Verdict::Pass,
    );
}

#[test]
fn fold_exit_follows_cli_priority() {
    // An empty batch checked nothing, so it is inconclusive.
    assert_eq!(fold_exit(&[]), 5);
    let pass = Finding {
        name: "a".into(),
        verdict: Verdict::Pass,
        interval: Interval::new(0.0, 1.0).unwrap(),
        mask: Mask::at_most(1.0).unwrap(),
        unit: "V",
    };
    let fail = Finding {
        verdict: Verdict::Fail,
        ..pass.clone()
    };
    let incl = Finding {
        verdict: Verdict::Inconclusive,
        ..pass.clone()
    };
    // Inconclusive beats Pass.
    assert_eq!(fold_exit(&[pass.clone(), incl.clone()]), 5);
    // Fail beats Inconclusive.
    assert_eq!(fold_exit(&[incl.clone(), fail.clone()]), 1);
    // Fail beats Pass.
    assert_eq!(fold_exit(&[pass.clone(), fail.clone()]), 1);
    // Reverse orderings must never swallow Fail or turn Inconclusive into Fail.
    assert_eq!(fold_exit(&[fail.clone(), pass.clone()]), 1);
    assert_eq!(fold_exit(&[incl.clone(), pass.clone()]), 5);
    assert_eq!(fold_exit(&[fail.clone(), incl.clone()]), 1);
    assert_eq!(fold_exit(&[fail, incl, pass]), 1);
}

#[test]
fn si_batch_grades_each_metric_and_folds_exit() {
    let mut batch = SiBatch::new();
    batch.grade(
        "passivity",
        Interval::new(0.0, 0.5).unwrap(),
        Mask::at_most(1.0).unwrap(),
        "sigma",
    );
    batch.grade(
        "tdr",
        Interval::new(48.0, 52.0).unwrap(),
        Mask::two_sided(49.0, 51.0).unwrap(),
        "ohm",
    );
    assert_eq!(batch.findings.len(), 2);
    assert_eq!(batch.findings[0].verdict, Verdict::Pass);
    assert_eq!(batch.findings[1].verdict, Verdict::Inconclusive);
    assert_eq!(batch.exit(), 5);
}

#[test]
fn finding_json_shape_is_result_v2_compatible() {
    let f = Finding {
        name: "eye_height".into(),
        verdict: Verdict::Pass,
        interval: Interval::new(0.2, 0.3).unwrap(),
        mask: Mask::at_least(0.1).unwrap(),
        unit: "V",
    };
    let j = f.to_json();
    assert!(j.contains("\"name\":\"eye_height\""), "{j}");
    assert!(j.contains("\"status\":\"pass\""), "{j}");
    assert!(j.contains("\"interval\":[0.2,0.3]"), "{j}");
    assert!(j.contains("\"mask\":{\"lower\":0.1,\"upper\":null}"), "{j}");
    assert!(j.contains("\"unit\":\"V\""), "{j}");
}

#[test]
fn error_display_and_exit_code_are_three() {
    let e = Interval::new(f64::NAN, 0.0).unwrap_err();
    assert_eq!(e.exit_code(), 3);
    // Display surface must be non-empty and finite.
    let s = format!("{e}");
    assert!(!s.is_empty());
}

#[test]
fn verdict_slug_is_stable() {
    assert_eq!(Verdict::Pass.as_str(), "pass");
    assert_eq!(Verdict::Fail.as_str(), "fail");
    assert_eq!(Verdict::Inconclusive.as_str(), "inconclusive");
}

#[test]
fn passivity_g3_scenario_pass_fail_inconclusive() {
    // sigma_max over 1001 frequencies, with a tolerance of 5e-4 on ΔS,
    // gives an interval of width ≈ 1e-3 around the measurement. Passivity
    // declares the upper mask at 1 + 1e-13 (Gershgorin bound).
    let upper = 1.0 + 1e-13;
    let mask = Mask::at_most(upper).unwrap();
    // Clearly passive.
    assert_eq!(
        check_interval(Interval::new(0.98, 0.9995).unwrap(), mask),
        Verdict::Pass,
    );
    // Clearly non-passive.
    assert_eq!(
        check_interval(Interval::new(1.001, 1.01).unwrap(), mask),
        Verdict::Fail,
    );
    // On the edge — interval straddles the mask so G3 demands exit 5.
    assert_eq!(
        check_interval(Interval::new(0.9999, 1.0 + 1e-9).unwrap(), mask),
        Verdict::Inconclusive,
    );
}

#[test]
fn tdr_g3_scenario_50_75_50_ohm_line() {
    // 50-75-50 Ω test line: apparent impedance interval around the step is
    // 75 Ω ± 0.75 Ω (1% measurement). Mask declares [45, 55].
    let mask = Mask::two_sided(45.0, 55.0).unwrap();
    let measured = Interval::new(74.25, 75.75).unwrap();
    assert_eq!(check_interval(measured, mask), Verdict::Fail);
}

#[test]
fn eye_mask_zero_height_fails_cleanly() {
    let mask = Mask::at_least(0.1).unwrap();
    let measured = Interval::new(-0.01, 0.01).unwrap();
    assert_eq!(check_interval(measured, mask), Verdict::Fail);
    let open = Interval::new(0.15, 0.2).unwrap();
    assert_eq!(check_interval(open, mask), Verdict::Pass);
}
