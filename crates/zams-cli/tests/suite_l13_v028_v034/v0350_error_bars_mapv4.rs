//! Clean-room integration tests for v0.35.0 T2 bilateral error-bars and MAP v4.
use zams_cli::error_bars::{
    check_actimes_settled, grade_bilateral, ActimesSettlement, ErrorBarStatus, LadderConfig, Limit,
    DEFAULT_DEPTH, MAX_DEPTH, MIN_DEPTH, STATUS_FAIL_VERIFIED, STATUS_INCONCLUSIVE_SPREAD,
    STATUS_VERIFIED,
};
use zams_cli::map_v4::{
    check_backend_capabilities, parse_schema, Capabilities, REASON_BACKEND_LACKS_4STATE_POWER,
    REASON_BACKEND_UNSUPPORTED, REASON_MAP_INVALID, REASON_MAP_SCHEMA_TOO_NEW,
    REASON_MAP_UNKNOWN_KEY,
};

fn default_config() -> LadderConfig {
    LadderConfig {
        depth: DEFAULT_DEPTH,
        reltol0: 1e-6,
        max_step0: 1e-9,
        abstol: 1e-15,
    }
}

#[test]
fn status_slugs_are_stable() {
    assert_eq!(ErrorBarStatus::Verified.slug(), "verified");
    assert_eq!(ErrorBarStatus::FailVerified.slug(), "fail_verified");
    assert_eq!(
        ErrorBarStatus::InconclusiveSpread.slug(),
        "inconclusive_spread"
    );
    assert_eq!(STATUS_VERIFIED, "verified");
    assert_eq!(STATUS_FAIL_VERIFIED, "fail_verified");
    assert_eq!(STATUS_INCONCLUSIVE_SPREAD, "inconclusive_spread");
}

#[test]
fn depth_bounds_are_two_through_seven() {
    assert_eq!(MIN_DEPTH, 2);
    assert_eq!(MAX_DEPTH, 7);
    assert_eq!(DEFAULT_DEPTH, 4);
    let mut bad = default_config();
    bad.depth = 1;
    assert!(bad.validate().is_err());
    bad.depth = 8;
    assert!(bad.validate().is_err());
    bad.depth = 4;
    assert!(bad.validate().is_ok());
}

#[test]
fn ladder_halves_reltol_and_max_step_each_rung() {
    let c = default_config();
    assert_eq!(c.reltol_at(0), 1e-6);
    assert_eq!(c.reltol_at(1), 5e-7);
    assert_eq!(c.reltol_at(2), 2.5e-7);
    assert_eq!(c.max_step_at(1), 5e-10);
}

#[test]
fn grade_pass_when_strictly_below_at_most() {
    let rungs = [1.0, 1.0001, 1.00001, 1.000005];
    let out = grade_bilateral(&rungs, &default_config(), &Limit::AtMost(2.0), false);
    assert_eq!(out.exit_code, 0);
    assert_eq!(out.reason_code, "PASS");
    assert_eq!(out.status, Some(ErrorBarStatus::Verified));
}

#[test]
fn grade_fail_when_strictly_above_at_most() {
    let rungs = [3.0, 2.9999, 2.99995, 2.999955];
    let out = grade_bilateral(&rungs, &default_config(), &Limit::AtMost(2.0), false);
    assert_eq!(out.exit_code, 1);
    assert_eq!(out.reason_code, "FAIL");
    assert_eq!(out.status, Some(ErrorBarStatus::FailVerified));
}

#[test]
fn grade_straddle_when_interval_crosses_limit() {
    // Non-converging close to the limit widens the spread across it.
    let rungs = [1.0, 2.5, 1.0, 2.5];
    let cfg = LadderConfig {
        depth: 4,
        reltol0: 1e-3,
        max_step0: 1e-9,
        abstol: 0.1,
    };
    let out = grade_bilateral(&rungs, &cfg, &Limit::AtMost(2.0), false);
    assert_eq!(out.exit_code, 5);
    // Non-monotone: last two rungs give identical verdict swings; choose a limit
    // that puts both inside and outside. The 1.0 is PASS, 2.5 is FAIL -> flip.
    assert!(
        out.reason_code == "NUMERICAL_SPREAD_STRADDLES_LIMIT"
            || out.reason_code == "MARGIN_REACHED_BY_SPREAD"
    );
    assert_eq!(out.status, Some(ErrorBarStatus::InconclusiveSpread));
}

#[test]
fn grade_flip_when_deepest_rung_changes_verdict() {
    // Rung N-1 is PASS (<=2), rung N is FAIL (>2): flip detected.
    let rungs = [1.9, 1.95, 1.99, 2.01];
    let cfg = LadderConfig {
        depth: 4,
        reltol0: 1e-9,
        max_step0: 1e-9,
        abstol: 0.0,
    };
    let out = grade_bilateral(&rungs, &cfg, &Limit::AtMost(2.0), false);
    assert_eq!(out.exit_code, 5);
    assert_eq!(out.reason_code, "MARGIN_REACHED_BY_SPREAD");
    assert_eq!(out.status, Some(ErrorBarStatus::InconclusiveSpread));
}

#[test]
fn grade_autonomous_returns_unsupported() {
    let rungs = [1.0, 1.0, 1.0, 1.0];
    let out = grade_bilateral(&rungs, &default_config(), &Limit::AtMost(2.0), true);
    assert_eq!(out.exit_code, 3);
    assert_eq!(out.reason_code, "ERROR_BARS_UNSUPPORTED_AUTONOMOUS");
    assert!(out.status.is_none());
}

#[test]
fn grade_diverged_on_nan() {
    let rungs = [1.0, f64::NAN, 1.0, 1.0];
    let out = grade_bilateral(&rungs, &default_config(), &Limit::AtMost(2.0), false);
    assert_eq!(out.exit_code, 4);
    assert_eq!(out.reason_code, "LADDER_DIVERGED");
    if let Some(s) = out.spread {
        assert!(!s.converged);
    }
}

#[test]
fn grade_diverged_on_infinity() {
    let rungs = [1.0, f64::INFINITY, 1.0, 1.0];
    let out = grade_bilateral(&rungs, &default_config(), &Limit::AtMost(2.0), false);
    assert_eq!(out.exit_code, 4);
    assert_eq!(out.reason_code, "LADDER_DIVERGED");
}

#[test]
fn richardson_used_when_monotone_contracting() {
    // |v_k - v_{k-1}| should be < 0.5 * |v_{k-1} - v_{k-2}|.
    // 1.0, 1.1, 1.14, 1.155: diffs 0.1, 0.04, 0.015 -> 0.015 < 0.5*0.04=0.02 yes
    let rungs = [1.0, 1.1, 1.14, 1.155];
    let out = grade_bilateral(&rungs, &default_config(), &Limit::AtMost(2.0), false);
    let s = out.spread.expect("spread present");
    assert!(s.converged, "expected converged, got {s:?}");
    assert!(s.richardson_used);
}

#[test]
fn richardson_falls_back_when_not_monotone() {
    // Non-contracting diffs: 1.0, 1.5, 1.9, 2.3: diffs 0.5, 0.4, 0.4
    let rungs = [1.0, 1.5, 1.9, 2.3];
    let out = grade_bilateral(&rungs, &default_config(), &Limit::AtMost(5.0), false);
    let s = out.spread.expect("spread present");
    assert!(!s.converged);
    assert!(!s.richardson_used);
}

#[test]
fn spread_floor_cap_at_reltol_times_v() {
    // When abstol is huge and reltol is tight, floor should fall back to reltol*|v|
    // unless 1e-12 * |v| caps it higher.
    let cfg = LadderConfig {
        depth: 4,
        reltol0: 1e-30,
        max_step0: 1e-12,
        abstol: 0.0,
    };
    let rungs = [1.0, 1.0, 1.0, 1.0];
    let out = grade_bilateral(&rungs, &cfg, &Limit::AtMost(2.0), false);
    let s = out.spread.expect("spread present");
    // 1e-12 * 1.0 = 1e-12 floor applies, not the tinier reltol.
    assert!(s.floor >= 1e-12 - 1e-24, "floor={} not >= 1e-12", s.floor);
}

#[test]
fn at_least_limit_bilateral_grading() {
    let pass_rungs = [5.0, 5.0, 5.0, 5.0];
    let out = grade_bilateral(&pass_rungs, &default_config(), &Limit::AtLeast(2.0), false);
    assert_eq!(out.exit_code, 0);
    let fail_rungs = [1.0, 1.0, 1.0, 1.0];
    let out = grade_bilateral(&fail_rungs, &default_config(), &Limit::AtLeast(2.0), false);
    assert_eq!(out.exit_code, 1);
}

#[test]
fn range_limit_bilateral_grading() {
    let rungs = [1.5, 1.5, 1.5, 1.5];
    let out = grade_bilateral(&rungs, &default_config(), &Limit::Range(1.0, 2.0), false);
    assert_eq!(out.exit_code, 0);
    let outside = [3.0, 3.0, 3.0, 3.0];
    let out = grade_bilateral(&outside, &default_config(), &Limit::Range(1.0, 2.0), false);
    assert_eq!(out.exit_code, 1);
}

#[test]
fn g2_witness_strict_half_boundary() {
    // h * max(0, Re(s)) == 0.5 is NOT unsettled (strict > threshold).
    let at = ActimesSettlement {
        dv: 0.0,
        di: 0.0,
        equilibrium_distance: 0.0,
        g2_growth: 0.5,
    };
    let out = check_actimes_settled(&[1.0e-9, 2.0e-9], 0.0, 1.0e-6, &at);
    assert_eq!(out.exit_code, 0, "0.5 is on the boundary, must not flag");

    let above = ActimesSettlement {
        dv: 0.0,
        di: 0.0,
        equilibrium_distance: 0.0,
        g2_growth: 0.5 + 1e-12,
    };
    let out = check_actimes_settled(&[1.0e-9, 2.0e-9], 0.0, 1.0e-6, &above);
    assert_eq!(out.exit_code, 5);
    assert_eq!(out.reason_code, "ACTIMES_UNSETTLED");
}

#[test]
fn actimes_recapture_drift_flags_unsettled() {
    let too_v = ActimesSettlement {
        dv: 1e-8,
        di: 0.0,
        equilibrium_distance: 0.0,
        g2_growth: 0.0,
    };
    let out = check_actimes_settled(&[1.0e-9], 0.0, 1.0e-6, &too_v);
    assert_eq!(out.reason_code, "ACTIMES_UNSETTLED");
    let too_i = ActimesSettlement {
        dv: 0.0,
        di: 1e-11,
        equilibrium_distance: 0.0,
        g2_growth: 0.0,
    };
    let out = check_actimes_settled(&[1.0e-9], 0.0, 1.0e-6, &too_i);
    assert_eq!(out.reason_code, "ACTIMES_UNSETTLED");
}

#[test]
fn actimes_invalid_range_rejects_out_of_order() {
    let at = ActimesSettlement {
        dv: 0.0,
        di: 0.0,
        equilibrium_distance: 0.0,
        g2_growth: 0.0,
    };
    let out = check_actimes_settled(&[2e-9, 1e-9], 0.0, 1e-6, &at);
    assert_eq!(out.exit_code, 3);
    assert_eq!(out.reason_code, "ACTIMES_INVALID_RANGE");
    let out = check_actimes_settled(&[-1.0e-9], 0.0, 1e-6, &at);
    assert_eq!(out.reason_code, "ACTIMES_INVALID_RANGE");
    let out = check_actimes_settled(&[2.0], 0.0, 1e-6, &at);
    assert_eq!(out.reason_code, "ACTIMES_INVALID_RANGE");
    let out = check_actimes_settled(&[f64::NAN], 0.0, 1e-6, &at);
    assert_eq!(out.reason_code, "ACTIMES_INVALID_RANGE");
}

#[test]
fn map_v3_rejects_snapshots_as_too_new() {
    let src = r#"{"schema_version":3,"structure":{"snapshots":[{"t":1e-9,"probes":["p"]}]}}"#;
    let err = parse_schema(src).unwrap_err();
    assert_eq!(err.exit_code, 3);
    assert_eq!(err.reason_code, REASON_MAP_SCHEMA_TOO_NEW);
}

#[test]
fn map_v3_rejects_power_domains_as_too_new() {
    let src = r#"{"schema_version":3,"power_domains":[{"rail":"vdd"}]}"#;
    let err = parse_schema(src).unwrap_err();
    assert_eq!(err.exit_code, 3);
    assert_eq!(err.reason_code, REASON_MAP_SCHEMA_TOO_NEW);
}

#[test]
fn map_v3_bare_is_accepted() {
    let src = r#"{"schema_version":3}"#;
    let m = parse_schema(src).expect("v3 bare must parse");
    assert_eq!(m.schema_version, 3);
    assert!(m.structure.snapshots.is_empty());
    assert!(m.power_domains.is_empty());
}

#[test]
fn map_v4_parses_snapshots_and_power_domains() {
    let src = r#"{
        "schema_version":4,
        "structure":{"snapshots":[
            {"t":1e-9,"probes":["pA","pB"]},
            {"t":2e-9,"probes":["pC"]}
        ]},
        "power_domains":[
            {"rail":"vdd","isolation":"iso_vdd","hysteresis_v":0.05,"hysteresis_i":0.0,"four_state":true}
        ]
    }"#;
    let m = parse_schema(src).unwrap();
    assert_eq!(m.schema_version, 4);
    assert_eq!(m.structure.snapshots.len(), 2);
    assert_eq!(m.structure.snapshots[0].t, 1e-9);
    assert_eq!(m.structure.snapshots[0].probes, vec!["pA", "pB"]);
    assert_eq!(m.power_domains.len(), 1);
    assert_eq!(m.power_domains[0].rail, "vdd");
    assert!(m.power_domains[0].four_state);
}

#[test]
fn map_v4_rejects_unknown_root_key() {
    let src = r#"{"schema_version":4,"ghost":1}"#;
    let err = parse_schema(src).unwrap_err();
    assert_eq!(err.exit_code, 3);
    assert_eq!(err.reason_code, REASON_MAP_UNKNOWN_KEY);
}

#[test]
fn map_v4_rejects_non_increasing_snapshot_time() {
    let src = r#"{"schema_version":4,"structure":{"snapshots":[
        {"t":2e-9,"probes":["p"]},
        {"t":1e-9,"probes":["q"]}
    ]}}"#;
    let err = parse_schema(src).unwrap_err();
    assert_eq!(err.exit_code, 3);
}

#[test]
fn map_v4_rejects_empty_probes() {
    let src = r#"{"schema_version":4,"structure":{"snapshots":[{"t":1e-9,"probes":[]}]}}"#;
    assert!(parse_schema(src).is_err());
}

#[test]
fn map_v4_rejects_negative_hysteresis() {
    let src = r#"{"schema_version":4,"power_domains":[{"rail":"vdd","hysteresis_v":-0.1}]}"#;
    assert!(parse_schema(src).is_err());
}

#[test]
fn backend_capability_snapshots_unsupported() {
    let src = r#"{"schema_version":4,"structure":{"snapshots":[{"t":1e-9,"probes":["p"]}]}}"#;
    let m = parse_schema(src).unwrap();
    let r = check_backend_capabilities(
        &m,
        &Capabilities {
            snapshots: false,
            four_state_power: true,
        },
    );
    assert_eq!(r, Some(REASON_BACKEND_UNSUPPORTED));
}

#[test]
fn backend_capability_four_state_power_missing() {
    let src = r#"{"schema_version":4,"power_domains":[{"rail":"vdd","four_state":true}]}"#;
    let m = parse_schema(src).unwrap();
    let r = check_backend_capabilities(
        &m,
        &Capabilities {
            snapshots: true,
            four_state_power: false,
        },
    );
    assert_eq!(r, Some(REASON_BACKEND_LACKS_4STATE_POWER));
}

#[test]
fn backend_capability_all_supported() {
    let src = r#"{
        "schema_version":4,
        "structure":{"snapshots":[{"t":1e-9,"probes":["p"]}]},
        "power_domains":[{"rail":"vdd","four_state":true}]
    }"#;
    let m = parse_schema(src).unwrap();
    assert_eq!(
        check_backend_capabilities(
            &m,
            &Capabilities {
                snapshots: true,
                four_state_power: true
            }
        ),
        None
    );
}

#[test]
fn bit_exact_determinism_eight_trials() {
    // Repeat 8 times; the pure numeric path must be bit-exact.
    let rungs = [1.0, 1.1, 1.14, 1.155];
    let cfg = default_config();
    let baseline = grade_bilateral(&rungs, &cfg, &Limit::AtMost(2.0), false);
    let b = baseline.spread.unwrap();
    for _ in 0..8 {
        let out = grade_bilateral(&rungs, &cfg, &Limit::AtMost(2.0), false);
        let s = out.spread.unwrap();
        assert_eq!(out.exit_code, baseline.exit_code);
        assert_eq!(out.reason_code, baseline.reason_code);
        assert_eq!(s.lo.to_bits(), b.lo.to_bits());
        assert_eq!(s.hi.to_bits(), b.hi.to_bits());
        assert_eq!(s.floor.to_bits(), b.floor.to_bits());
    }
}

#[test]
fn source_files_contain_no_forbidden_word() {
    use std::path::Path;
    // Build the forbidden token at runtime so the test file itself stays clean.
    let forbidden: String = ['c', 'e', 'r', 't', 'i', 'f', 'i', 'e', 'd']
        .iter()
        .collect();
    for p in ["src/error_bars.rs", "src/cosim/map_v4.rs"] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(p);
        let s = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("read {p}: {e}"));
        for line in s.lines() {
            for tok in line
                .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                .filter(|t| !t.is_empty())
            {
                assert_ne!(
                    tok.to_ascii_lowercase(),
                    forbidden,
                    "forbidden word in {p}: {line}"
                );
            }
        }
    }
}

#[test]
fn truncated_ladder_is_never_a_verdict() {
    // The configuration asks for four rungs. Fewer cannot pass or fail.
    let cfg = default_config();
    for value in [1.0, 3.0] {
        for depth in 1..cfg.depth {
            let out = grade_bilateral(&vec![value; depth], &cfg, &Limit::AtMost(2.0), false);
            assert_eq!(out.exit_code, 5, "value={value} depth={depth}");
            assert_eq!(out.reason_code, "LADDER_DEPTH_INSUFFICIENT");
            assert_eq!(out.status, Some(ErrorBarStatus::InconclusiveSpread));
        }
    }
    let full = grade_bilateral(&vec![1.0; cfg.depth], &cfg, &Limit::AtMost(2.0), false);
    assert_eq!(full.exit_code, 0);
}

#[test]
fn ladder_longer_than_configured_is_rejected_before_any_tolerance() {
    // Rung 64 and beyond would shift past the width of the tolerance divisor.
    for depth in [MIN_DEPTH, DEFAULT_DEPTH, MAX_DEPTH] {
        let cfg = LadderConfig {
            depth,
            ..default_config()
        };
        for len in [depth + 1, 64, 65, 66, 1000] {
            for value in [1.0, f64::NAN, f64::INFINITY] {
                let out = grade_bilateral(&vec![value; len], &cfg, &Limit::AtMost(2.0), false);
                assert_eq!(out.exit_code, 3, "{len} values for {depth} rungs");
                assert_eq!(out.reason_code, "LADDER_DEPTH_EXCEEDED");
                assert!(out.status.is_none() && out.spread.is_none());
            }
        }
    }
}

#[test]
fn invalid_limits_are_rejected() {
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for limit in [
        Limit::AtMost(inf),
        Limit::AtMost(nan),
        Limit::AtLeast(-inf),
        Limit::AtLeast(nan),
        Limit::Range(0.0, inf),
        Limit::Range(nan, 1.0),
        Limit::Range(2.0, 1.0),
    ] {
        let out = grade_bilateral(&[1.0; 4], &default_config(), &limit, false);
        assert_eq!(out.exit_code, 3, "{limit:?}");
        assert_eq!(out.reason_code, "LIMIT_INVALID");
        assert!(out.status.is_none());
    }
    // A degenerate range is a valid equality limit.
    assert!(Limit::Range(1.0, 1.0).is_valid());
}

#[test]
fn empty_actimes_is_not_a_vacuous_pass() {
    let settled = ActimesSettlement {
        dv: 0.0,
        di: 0.0,
        equilibrium_distance: 0.0,
        g2_growth: 0.0,
    };
    let out = check_actimes_settled(&[], 0.0, 1e-6, &settled);
    assert_eq!(out.exit_code, 3);
    assert_eq!(out.reason_code, "ACTIMES_INVALID_RANGE");
}

#[test]
fn map_rejects_trailing_content() {
    for version in [3, 4] {
        let root = format!(r#"{{"schema_version":{version}}}"#);
        for tail in ["garbage", "{}", ",", " \n\t]", "\u{a0}"] {
            let err = parse_schema(&format!("{root}{tail}")).unwrap_err();
            assert_eq!(err.exit_code, 3, "v{version} {tail:?}");
            assert_eq!(err.reason_code, REASON_MAP_INVALID);
        }
        parse_schema(&format!("{root} \r\n\t")).expect("trailing whitespace");
    }
}
