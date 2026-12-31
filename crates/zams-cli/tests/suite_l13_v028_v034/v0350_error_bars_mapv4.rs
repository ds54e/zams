//! Clean-room integration tests for v0.35.0 T2 bilateral error-bars and MAP v4.
use zams_cli::error_bars::{
    check_actimes_settled, grade_bilateral, ActimesSettlement, ErrorBarStatus, LadderConfig, Limit,
    Spec, DEFAULT_DEPTH, MAX_DEPTH, MIN_DEPTH, STATUS_FAIL_VERIFIED, STATUS_INCONCLUSIVE_SPREAD,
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
    for dc in [0., 5., 12.] {
        let rungs = [1.0, 1.1, 1.14, 1.155].map(|v| v + dc);
        let out = grade_bilateral(&rungs, &default_config(), &Limit::AtMost(2.0 + dc), false);
        assert_eq!(out.exit_code, 0, "{out:?}");
        let s = out.spread.expect("spread present");
        assert!(s.converged, "expected converged, got {s:?}");
        assert!(s.richardson_used);
    }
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
fn bracket_convergence_requires_agreement_within_the_floor() {
    let cfg = LadderConfig {
        depth: 2,
        abstol: 0.125,
        ..default_config()
    };
    for (last, code) in [(1., 0), (1.125, 0), (1.125_f64.next_up(), 5)] {
        let out = grade_bilateral(&[1., last], &cfg, &Limit::Range(0., 2.), false);
        assert_eq!(out.exit_code, code);
        let spread = out.spread.unwrap();
        assert!(!spread.richardson_used);
        assert_eq!(spread.converged, code == 0);
    }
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
    for src in [
        r#"{"schema_version":3,"power_domains":[{"rail":"vdd"}]}"#,
        r#"{"schema_version":3,"structure":{"settings":{"power_domains":[]}}}"#,
        r#"{"schema_version":3,"observe":{"power_domains":[]}}"#,
    ] {
        let err = parse_schema(src).unwrap_err();
        assert_eq!(err.exit_code, 3);
        assert_eq!(err.reason_code, REASON_MAP_SCHEMA_TOO_NEW);
    }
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
fn map_v4_rejects_unknown_nested_keys() {
    for src in [
        r#"{"schema_version":4,"structure":{"snapshots":[{"t":0,"probes":["a"],"ghost":1}]}}"#,
        r#"{"schema_version":4,"power_domains":[{"rail":"vdd","ghost":1}]}"#,
    ] {
        let err = parse_schema(src).unwrap_err();
        assert_eq!(err.exit_code, 3);
        assert_eq!(err.reason_code, REASON_MAP_UNKNOWN_KEY);
    }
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

#[test]
fn error_bar_specs_parse_inclusive_limits() {
    let parse = |text: &str| Spec::parse_list(text, |s| s.parse().ok());
    let specs = parse("a <= 1, b >= -2,0 <= c <= 3").unwrap();
    let bounds: Vec<_> = specs
        .iter()
        .map(|s| (s.name.as_str(), s.limit.bounds()))
        .collect();
    assert_eq!(
        bounds,
        [
            ("a", (None, Some(1.0))),
            ("b", (Some(-2.0), None)),
            ("c", (Some(0.0), Some(3.0))),
        ]
    );
    for bad in [
        "",
        "a",
        "a < 1",
        "a <= x",
        "a <= inf",
        "3 <= a <= 1",
        "a <= 1,",
        "a <= 1 2",
    ] {
        assert!(parse(bad).is_err(), "{bad:?}");
    }
}

// v(out) = 1 - exp(-t/tau) with tau = 1 us, driven through a 1 ns ramp.
const RC: &str = "RC charge
V1 in 0 PWL(0 0 1n 1)
R1 in out 1k
C1 out 0 1n
.tran 20n 2u
.meas tran vmid FIND v(out) AT=1u
.meas tran vend FIND v(out) AT=2u
.meas tran never WHEN v(out)=5
.end
";

struct Bench(std::path::PathBuf);

impl Bench {
    fn new(name: &str) -> Self {
        let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
            .join(format!("error-bars-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn sim(&self, deck: &str, args: &[&str]) -> (i32, String, String) {
        std::fs::write(self.0.join("rc.sp"), deck).unwrap();
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(["sim", "rc.sp"])
            .args(args)
            .output()
            .unwrap();
        (
            out.status.code().unwrap(),
            String::from_utf8(out.stdout).unwrap(),
            String::from_utf8(out.stderr).unwrap(),
        )
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn resolved_deck() -> String {
    RC.replace(".meas tran never WHEN v(out)=5\n", "")
}

/// The first number after `"key":` in `text`.
fn number(text: &str, key: &str) -> f64 {
    let key = format!("\"{key}\":");
    let tail = &text[text.find(&key).unwrap_or_else(|| panic!("{key} in {text}")) + key.len()..];
    let end = tail.find([',', '}', ']']).unwrap();
    tail[..end].parse().unwrap()
}

/// The run's `error_bars` array, which ends with the last entry's rungs.
fn error_bars(doc: &str) -> &str {
    let start = doc.find("\"error_bars\":[").expect(doc);
    let tail = &doc[start..];
    &tail[..tail.find("]}]").expect(doc) + 3]
}

#[test]
fn sim_error_bars_pass_brackets_the_analytic_value() {
    let bench = Bench::new("pass");
    let (code, doc, err) = bench.sim(
        &resolved_deck(),
        &["--error-bars", "0.6 <= VMID <= 0.7, vend >= 800m", "--json"],
    );
    assert_eq!(code, 0, "{doc} {err}");
    assert!(doc.contains(r#""schema":"zams.result/3""#) && doc.contains(r#""status":"PASS""#));
    let bars = error_bars(&doc);
    assert_eq!(bars.matches(r#""status":"verified""#).count(), 2, "{bars}");
    assert_eq!(number(bars, "depth"), DEFAULT_DEPTH as f64);
    let ramp = |t: f64| 1.0 - (-t).exp() * (0.001f64.exp() - 1.0) / 0.001;
    let (first, second) = bars.split_at(bars.find(r#"{"name":"vend""#).unwrap());
    for (entry, exact) in [(first, ramp(1.0)), (second, ramp(2.0))] {
        let (lo, hi) = (number(entry, "lo"), number(entry, "hi"));
        assert!(lo <= exact && exact <= hi, "{exact} outside [{lo}, {hi}]");
        assert!(hi - lo < 1e-2, "[{lo}, {hi}]");
    }
    // Each rung halves both tolerances.
    let rungs: Vec<_> = first.split(r#"{"reltol":"#).skip(1).collect();
    assert_eq!(rungs.len(), DEFAULT_DEPTH);
    for pair in rungs.windows(2) {
        let reltol = |s: &str| s.split(',').next().unwrap().parse::<f64>().unwrap();
        assert_eq!(reltol(pair[0]), 2.0 * reltol(pair[1]));
        assert_eq!(
            number(pair[0], "max_step"),
            2.0 * number(pair[1], "max_step")
        );
    }
    // Rung 0 repeats the main run.
    assert_eq!(number(rungs[0], "value"), {
        let metric = &doc[doc.find(r#"{"name":"vmid","value""#).expect(&doc)..];
        number(metric, "value")
    });
    assert!(doc.contains(r#""kind":"error_bars""#));
}

#[test]
fn sim_error_bars_reject_underresolved_ringing_and_bound_the_resolved_endpoint() {
    let bench = Bench::new("ringing");
    let ring = "Series RLC
V1 in 0 PWL(0 0 1n 1)
R1 in a 1.6
L1 a out 10u
C1 out 0 1n
.tran 200n 14329.1755n
.meas tran vend FIND v(out) AT=14329.1755n
.end";
    // Average the unit step response over the 1 ns input ramp.
    let alpha = 1.6 / (2. * 10e-6);
    let omega = (1.0_f64 / (10e-6 * 1e-9) - alpha * alpha).sqrt();
    let integral = |t: f64| {
        let (sin, cos) = (omega * t).sin_cos();
        (-alpha * t).exp() * ((omega - alpha * alpha / omega) * sin - 2. * alpha * cos)
            / (omega * omega + alpha * alpha)
    };
    let stop = 14329.1755e-9;
    let exact = 1. - (integral(stop) - integral(stop - 1e-9)) / 1e-9;
    assert!((exact - 0.89650009).abs() < 1e-8);
    for dc in [0., 5., 12.] {
        let ring = ring.replace("PWL(0 0 1n 1)", &format!("PWL(0 {dc} 1n {})", dc + 1.));
        let exact = exact + dc;
        // The 5 ns ladder crosses the limit on its first rung. Keep that
        // excursion until the h/16 solve confirms the apparent order.
        for (step, depth, op, exit) in [
            ("200n", 4, ">=", 5),
            ("200n", 4, "<=", 5),
            ("5n", 4, "<=", 5),
            ("5n", 4, ">=", 5),
            ("5n", 5, "<=", 0),
            ("5n", 5, ">=", 1),
        ] {
            let deck = ring.replace("200n", step);
            let spec = format!("vend {op} {}", dc + 0.905);
            let mut baseline = None;
            for threads in ["1", "4", "8"] {
                let mut args = vec!["--error-bars", &spec, "--threads", threads, "--json"];
                if depth == 5 {
                    args.extend(["--error-bars-depth", "5"]);
                }
                let (code, doc, err) = bench.sim(&deck, &args);
                assert_eq!(code, exit, "{doc} {err}");
                let bar = error_bars(&doc);
                assert_eq!(baseline.get_or_insert_with(|| bar.to_owned()), bar);
                assert_eq!(number(bar, "depth"), f64::from(depth));
                if exit == 5 {
                    assert!(bar.contains(r#""status":"inconclusive_spread""#));
                }
                if step == "200n" {
                    assert!(bar.contains(r#""converged":false,"depth":4"#));
                } else {
                    assert!(bar.contains(r#""estimator":"richardson","converged":true"#));
                    assert!(
                        number(bar, "lo") <= exact && exact <= number(bar, "hi"),
                        "{bar}"
                    );
                }
            }
        }
    }
}

#[test]
fn richardson_needs_consistent_orders_and_more_than_one_small_change() {
    for values in [
        [1.5, 1., 1.25, 1.3125],    // reversal
        [0., 1., 1.375, 1.46875],   // order change
        [0., 1., 1.25, 1.25],       // isolated plateau
        [0., 1., 1.25, 1.25000001], // cancellation
    ] {
        let out = grade_bilateral(&values, &default_config(), &Limit::AtMost(2.), false);
        assert_eq!(out.exit_code, 5, "{values:?}");
        assert!(!out.spread.unwrap().converged);
    }
}

#[test]
fn near_quadratic_ratios_can_still_hide_a_phase_error() {
    // Sampled series RLC endpoint with a 42.928 ps ramp at 675.728 ns.
    // Ratios of 0.244 and 0.251 agree closely, but the analytic endpoint
    // lies on the opposite side of the final sample from the extrapolate.
    let rungs = [
        0.9877542073535204,
        0.9847100937935757,
        0.9839672698585183,
        0.9837804926204043,
    ];
    let exact = 0.9846023183464693;
    let result = grade_bilateral(&rungs, &default_config(), &Limit::AtMost(0.9842), false);
    assert_eq!(result.exit_code, 5);
    let spread = result.spread.unwrap();
    assert!(spread.lo <= exact && exact <= spread.hi);
}

#[test]
fn consistent_ratios_with_a_large_lc_excursion_are_inconclusive() {
    // Lossless series LC step response at ωT ≈ 428.630, starting at ωh ≈ 1.0016.
    // The true endpoint is 0.80417, well above the apparent limit near 0.31.
    // Even a floor covering both final differences must not mask this span.
    let loose = LadderConfig {
        abstol: 0.11,
        ..default_config()
    };
    for (rungs, threshold) in [
        ([0.96802, 0.44206, 0.33633, 0.31421], 0.5),
        ([5.96802, 5.44206, 5.33633, 5.31421], 5.5),
        ([12.96802, 12.44206, 12.33633, 12.31421], 12.5),
    ] {
        for cfg in [default_config(), loose] {
            for limit in [Limit::AtMost(threshold), Limit::AtLeast(threshold)] {
                let out = grade_bilateral(&rungs, &cfg, &limit, false);
                assert_eq!(out.exit_code, 5, "{limit:?} {out:?}");
                assert_eq!(out.reason_code, "LADDER_NOT_CONVERGED");
                assert_eq!(out.status, Some(ErrorBarStatus::InconclusiveSpread));
                let spread = out.spread.unwrap();
                assert!(!spread.richardson_used && !spread.converged);
                assert!(spread.lo <= rungs[3] && spread.hi >= rungs[0], "{spread:?}");
            }
        }
    }
}

#[test]
fn aliased_lc_step_can_mimic_second_order_at_every_refinement() {
    // Lossless LC step after 457 coarse steps at ωh = 0.979157. Both
    // ratios are near 1/4, yet the true endpoint is about 0.799171 V.
    let exact = 1. - (457. * 0.979157_f64).cos();
    for dc in [0., 5., 12.] {
        let rungs = [0.861415, 0.441193, 0.337012, 0.311393].map(|v| v + dc);
        for limit in [Limit::AtMost(dc + 0.5), Limit::AtLeast(dc + 0.5)] {
            let out = grade_bilateral(&rungs, &default_config(), &limit, false);
            assert_eq!(out.exit_code, 5, "{limit:?} {out:?}");
            assert_eq!(out.status, Some(ErrorBarStatus::InconclusiveSpread));
            let spread = out.spread.unwrap();
            assert!(
                spread.lo <= exact + dc && exact + dc <= spread.hi,
                "{spread:?}"
            );
        }
    }
}

#[test]
fn flat_tail_keeps_the_coarse_excursion_in_the_bracket() {
    // The final two changes fit the fine floor (1.5 µV), and the whole
    // ladder fits the coarse floor (12 µV). Only the first rung crosses.
    let rungs = [12.000010, 12.000001, 12., 12.];
    for limit in [Limit::AtMost(12.000005), Limit::AtLeast(12.000005)] {
        let out = grade_bilateral(&rungs, &default_config(), &limit, false);
        assert_eq!(out.exit_code, 5, "{out:?}");
        let spread = out.spread.unwrap();
        assert!(spread.converged && !spread.richardson_used);
        assert!(spread.lo <= rungs[3] && spread.hi >= rungs[0]);
    }
}

#[test]
fn rapidly_contracting_cluster_can_settle_below_the_fine_floor() {
    let rungs = [12.0001, 12.000001, 12.0000001, 12.];
    let out = grade_bilateral(&rungs, &default_config(), &Limit::AtMost(12.001), false);
    assert_eq!(out.exit_code, 0, "{out:?}");
    let spread = out.spread.unwrap();
    assert!(spread.converged && !spread.richardson_used);
    assert!(spread.lo <= rungs[3] && spread.hi >= rungs[0]);
}

#[test]
fn richardson_checks_the_excursion_before_the_last_four_rungs() {
    // The last four readings alone follow an exact quadratic error law.
    let cfg = LadderConfig {
        depth: 5,
        ..default_config()
    };
    let rungs = [-2., -1., -1.0625, -1.078125, -1.08203125];
    let out = grade_bilateral(&rungs, &cfg, &Limit::AtMost(0.), false);
    assert_eq!(out.exit_code, 5, "{out:?}");
    assert!(!out.spread.unwrap().richardson_used);
}

#[test]
fn high_q_stop_time_sweep_bounds_converged_trapezoidal_endpoints() {
    use zams_solve::Complex64;

    // Normalize the damped angular frequency to one. For a series RLC step
    // the decaying mode has pole p = -α + i and initial coefficient 1 - iα.
    // Trapezoidal integration advances it by (1 + ph/2) / (1 - ph/2).
    for (alpha, h) in [(0., 2.), (0., 1.0016), (0.001, 1.), (0.001, 0.05)] {
        let cfg = LadderConfig {
            max_step0: h,
            ..default_config()
        };
        let advance = |dt: f64| {
            let one = Complex64::new(1., 0.);
            let half = Complex64::new(-alpha, 1.) * (dt * 0.5);
            (one + half) / (one - half)
        };
        let mut mode = [Complex64::new(1., -alpha); 4];
        let mut steps = [0.; 4];
        let offsets = [0., 5., 12.];
        let mut verified = [0; 3];
        for i in 200..=50_000 {
            let t = f64::from(i) * 0.01;
            // Keep each grid fixed. Shorten only the step landing on t.
            let rungs: [f64; 4] = std::array::from_fn(|k| {
                let dt = cfg.max_step_at(k);
                while (steps[k] + 1.) * dt <= t {
                    mode[k] = mode[k] * advance(dt);
                    steps[k] += 1.;
                }
                1. - (mode[k] * advance(t - steps[k] * dt)).re
            });
            let exact = 1. - (-alpha * t).exp() * (t.cos() + alpha * t.sin());
            for (dc, count) in offsets.into_iter().zip(&mut verified) {
                let rungs = rungs.map(|v| v + dc);
                let exact = exact + dc;
                let threshold = 1. + dc;
                for (limit, miss) in [
                    (Limit::AtMost(threshold), exact > threshold),
                    (Limit::AtLeast(threshold), exact < threshold),
                ] {
                    let out = grade_bilateral(&rungs, &cfg, &limit, false);
                    let spread = out.spread.unwrap();
                    if spread.converged {
                        assert!(
                            spread.lo <= exact && exact <= spread.hi,
                            "α={alpha} h={h} t={t} dc={dc} exact={exact} {rungs:?} {spread:?}"
                        );
                    }
                    if out.exit_code != 5 {
                        assert_eq!(out.exit_code, i32::from(miss), "{out:?}");
                        *count += 1;
                    }
                }
            }
        }
        for (dc, count) in offsets.into_iter().zip(verified) {
            assert!(count > 0, "α={alpha} h={h} dc={dc}");
        }
    }
}

#[test]
fn sim_error_bars_cannot_verify_a_slow_ladder() {
    let bench = Bench::new("slow");
    let ring = "Series RLC overshoot
V1 in 0 PWL(0 0 1n 1)
R1 in a 10
L1 a out 10u
C1 out 0 1n
.tran 20n 5u
.meas tran pk max v(out)
.end";
    let rc = resolved_deck().replace("20n 2u", "500n 5u");
    // Both brackets end below the limit, though the analytic peak (1.854464)
    // and ramp response (0.6319366) exceed it. Reversing the inequality risks
    // a false fail. At depth three the RC ladder changes direction.
    for (deck, name, limit, extra) in [
        (ring, "pk", 1.8535, &["--method", "be"][..]),
        (rc.as_str(), "vmid", 0.63191, &[][..]),
        (rc.as_str(), "vmid", 0.63191, &["--error-bars-depth", "3"]),
    ] {
        for op in ["<=", ">="] {
            let spec = format!("{name} {op} {limit}");
            let (code, doc, err) =
                bench.sim(deck, &[extra, &["--error-bars", &spec, "--json"]].concat());
            assert_eq!(code, 5, "{doc} {err}");
            let bars = error_bars(&doc);
            assert!(number(bars, "hi") < limit);
            assert!(bars.contains(r#""estimator":"bracket","converged":false"#));
            assert!(
                bars.contains(r#""status":"inconclusive_spread","reason":"LADDER_NOT_CONVERGED""#)
            );
        }
    }
}

#[test]
fn sim_error_bars_fail_and_straddle_have_distinct_exits() {
    let bench = Bench::new("fail");
    let deck = resolved_deck();
    let (code, doc, _) = bench.sim(&deck, &["--error-bars", "vmid <= 0.5", "--json"]);
    assert_eq!(code, 1, "{doc}");
    assert!(error_bars(&doc).contains(r#""status":"fail_verified","reason":"FAIL","exit_code":1"#));
    assert!(doc.contains(r#""status":"FAIL""#));

    // Put the limit inside the measured bar.
    let value = number(error_bars(&doc), "value");
    let spec = format!("vmid <= {value:e}");
    let (code, doc, _) = bench.sim(&deck, &["--error-bars", &spec, "--json"]);
    assert_eq!(code, 5, "{doc}");
    assert!(error_bars(&doc).contains(r#""status":"inconclusive_spread""#));

    // The text report has the same exit code and keeps the grade on stderr.
    let (code, out, err) = bench.sim(&deck, &["--probe", "v(out)", "--error-bars", "vmid <= 0.5"]);
    assert_eq!(code, 1, "{err}");
    assert!(out.starts_with("time_s,v(out)") && !out.contains("error_bars"));
    assert!(
        err.contains("error_bars vmid: FAIL fail_verified value in ["),
        "{err}"
    );
}

#[test]
fn sim_error_bars_unresolved_measurement_is_inconclusive() {
    let bench = Bench::new("unresolved");
    let (code, doc, _) = bench.sim(RC, &["--error-bars", "never <= 1", "--json"]);
    assert_eq!(code, 5, "{doc}");
    let bars = &doc[doc.find("\"error_bars\":[").unwrap()..];
    assert!(bars.contains(r#""status":null,"reason":"MEASUREMENT_UNRESOLVED""#));
}

#[test]
fn sim_error_bars_grade_each_sweep_point() {
    let bench = Bench::new("sweep");
    let deck = resolved_deck()
        .replace("R1 in out 1k", ".param r=1k\nR1 in out {r}")
        .replace(".tran", ".step param r list 1k 4k\n.tran");
    let (code, doc, _) = bench.sim(&deck, &["--error-bars", "vmid >= 0.5", "--json"]);
    assert_eq!(code, 1, "{doc}");
    assert_eq!(doc.matches("\"error_bars\":[").count(), 2);
    assert_eq!(doc.matches(r#""status":"verified""#).count(), 1);
    assert_eq!(doc.matches(r#""status":"fail_verified""#).count(), 1);
}

#[test]
fn sim_error_bars_depth_sets_the_rung_count() {
    let bench = Bench::new("depth");
    for depth in [MIN_DEPTH, MAX_DEPTH] {
        let n = depth.to_string();
        let args = [
            "--error-bars",
            "vmid <= 0.7",
            "--error-bars-depth",
            &n,
            "--json",
        ];
        let (code, doc, _) = bench.sim(&resolved_deck(), &args);
        assert_eq!(code, 0, "{doc}");
        assert_eq!(error_bars(&doc).matches("\"reltol\":").count(), depth);
    }
}

#[test]
fn sim_error_bars_reject_invalid_requests() {
    let bench = Bench::new("usage");
    let deck = resolved_deck();
    let ok = "vmid <= 0.7";
    for (args, message) in [
        (
            &["--error-bars", ok, "--error-bars-depth", "1"][..],
            "2 through 7",
        ),
        (
            &["--error-bars", ok, "--error-bars-depth", "8"],
            "2 through 7",
        ),
        (
            &["--error-bars", ok, "--error-bars-depth", "x"],
            "2 through 7",
        ),
        (&["--error-bars-depth", "3"], "requires --error-bars"),
        (&["--error-bars"], "missing value"),
        (&["--error-bars", "vmid < 0.7"], "expected 'NAME <= X'"),
        (&["--error-bars", "1 <= vmid <= 0"], "expected 'NAME <= X'"),
        (&["--error-bars", "nope <= 1"], "no .meas tran named"),
        (&["--error-bars", ok, "--preset", "mx"], "--preset cx"),
        (&["--error-bars", ok, "--tral", "on"], "--tral off"),
        (&["--error-bars", ok, "--preset", "ax"], "--preset cx"),
        (&["--error-bars", ok, "--restart", "x"], "--restart"),
        (
            &["--error-bars", ok, "--noise-fmax", "1g"],
            "noise to be off",
        ),
    ] {
        let (code, _, err) = bench.sim(&deck, args);
        assert_eq!(code, 2, "{args:?} {err}");
        assert!(err.contains(message), "{args:?} {err}");
        let (code, doc, _) = bench.sim(&deck, &[args, &["--json"]].concat());
        assert_eq!(code, 2, "{args:?} {doc}");
        assert!(doc.contains(r#""exit_code":2"#), "{args:?} {doc}");
    }
}

#[test]
fn sim_without_error_bars_adds_no_fields() {
    let bench = Bench::new("absent");
    let (code, doc, err) = bench.sim(&resolved_deck(), &["--json"]);
    assert_eq!(code, 0, "{err}");
    assert!(!doc.contains("error_bars") && doc.contains(r#""checks":[]"#));
    assert!(!err.contains("error_bars"));
}

#[test]
fn sim_error_bars_reject_autonomous_decks() {
    let bench = Bench::new("autonomous");
    let deck = resolved_deck().replace(".tran", ".hb auto 1meg 5\n.tran");
    let args = ["--error-bars", "vmid <= 1, vend <= 1"];
    let (code, doc, err) = bench.sim(&deck, &[&args[..], &["--json"]].concat());
    assert_eq!(code, 3, "{doc} {err}");
    let bars = r#""status":null,"reason":"ERROR_BARS_UNSUPPORTED_AUTONOMOUS","exit_code":3"#;
    assert_eq!(doc.matches(bars).count(), 2, "{doc}");
    // No rung is solved for a deck that cannot be graded.
    assert_eq!(doc.matches(r#""rungs":[]"#).count(), 2, "{doc}");
    let (code, _, err) = bench.sim(&deck, &args);
    assert_eq!(code, 3, "{err}");
    // A forced HB card does not make the deck autonomous.
    let (code, doc, _) = bench.sim(
        &deck.replace("auto ", ""),
        &[&args[..], &["--json"]].concat(),
    );
    assert_eq!(code, 0, "{doc}");
}

#[test]
fn sim_error_bars_measure_on_the_selected_wave_grid() {
    // A resistive deck projects print samples but not accepted ones, so the
    // two grids measure different values between solver steps.
    let deck = "Resistive divider
V1 in 0 SIN(0 1 1meg)
R1 in out 1k
R2 out 0 1k
.tran 10n 2u
.meas tran at FIND v(out) AT=0.3331u
.meas tran top MAX v(out)
.end
";
    let bench = Bench::new("grid");
    let run = |grid: &str| {
        let (code, doc, err) = bench.sim(
            deck,
            &[
                "--wave-out",
                "wave",
                "--wave-grid",
                grid,
                "--error-bars",
                "at <= 1, top <= 1",
                "--json",
            ],
        );
        assert_eq!(code, 0, "{doc} {err}");
        ["at", "top"].map(|name| {
            let main = number(&doc[doc.find("\"measurements\":{").unwrap()..], name);
            let bars = error_bars(&doc);
            let entry = &bars[bars.find(&format!(r#"{{"name":"{name}""#)).unwrap()..];
            let rung = &entry[entry.find("\"rungs\":[").unwrap()..];
            assert_eq!(number(rung, "value"), main, "{grid} {name}");
            main
        })
    };
    let (print, accepted) = (run("print"), run("accepted"));
    assert_ne!(print[0], accepted[0]);
    assert_ne!(print[1], accepted[1]);
}

#[test]
fn sim_error_bars_report_nonfinite_measurements_as_divergence() {
    let bench = Bench::new("nonfinite");
    let deck = resolved_deck().replace(
        ".end\n",
        ".meas tran pole PARAM='1/(vmid-vmid)'\n.meas tran after PARAM='pole+1'\n.end\n",
    );
    for name in ["pole", "after"] {
        let spec = format!("{name} <= 1");
        let (code, doc, err) = bench.sim(&deck, &["--error-bars", &spec, "--json"]);
        assert_eq!(code, 4, "{doc} {err}");
        let bars = error_bars(&doc);
        assert!(
            bars.contains(r#""status":null,"reason":"LADDER_DIVERGED","exit_code":4"#),
            "{bars}"
        );
        assert_eq!(bars.matches(r#""value":null}"#).count(), DEFAULT_DEPTH);
        let (code, _, err) = bench.sim(&deck, &["--error-bars", &spec]);
        assert_eq!(code, 4, "{err}");
        assert!(err.contains("LADDER_DIVERGED") && !err.contains("NaN"));
    }
}

#[test]
fn error_bar_specs_reject_duplicate_names() {
    let parse = |text: &str| Spec::parse_list(text, |s| s.parse().ok());
    for text in ["a <= 1, a >= 0", "a <= 1, b <= 1, A <= 1"] {
        let err = parse(text).unwrap_err();
        assert!(err.contains("more than once"), "{err}");
    }
    let bench = Bench::new("duplicate");
    let args = ["--error-bars", "vmid <= 0.7, VMID >= 0.6"];
    for extra in [&[][..], &["--json"]] {
        let (code, out, err) = bench.sim(&resolved_deck(), &[&args[..], extra].concat());
        assert_eq!(code, 2, "{out} {err}");
        assert!(err.contains("more than once"), "{err}");
    }
}

// Diode bias switched from 1 V to 3 V at 2 ms: rd and the RC pole move.
const ACTIMES_DECK: &str = "switched diode bias
Vb b 0 PWL(0 1 2m 1 2.01m 3)
Rb b d 1k
D1 d 0 dmod
C1 d 0 1n
Iac 0 d DC 0 AC 1
.model dmod D(IS=1e-14)
.tran 1u 4m
.ac dec 5 1k 100meg
.end
";

fn actimes_dir(tag: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("actimes-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("sw.sp"), ACTIMES_DECK).unwrap();
    for v in ["1", "3"] {
        let deck = ACTIMES_DECK.replace("PWL(0 1 2m 1 2.01m 3)", &format!("DC {v}"));
        std::fs::write(dir.join(format!("dc{v}.sp")), deck).unwrap();
    }
    dir
}

fn zams_in(dir: &std::path::Path, args: &[&str]) -> std::process::Output {
    std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

// (frequency, magnitude) pairs of each `--actimes` snapshot table.
fn actimes_tables(stdout: &str) -> Vec<Vec<(f64, f64)>> {
    let mut tables: Vec<Vec<(f64, f64)>> = Vec::new();
    for line in stdout.lines() {
        if line.starts_with("# actimes ") {
            assert!(line.contains("reason_code=PASS"), "{line}");
            tables.push(Vec::new());
        } else if !line.starts_with("frequency") {
            let cols: Vec<f64> = line.split(',').map(|c| c.parse().unwrap()).collect();
            tables.last_mut().unwrap().push((cols[0], cols[1]));
        }
    }
    tables
}

fn dc_biased_ac(dir: &std::path::Path, deck: &str) -> Vec<(f64, f64)> {
    let out = zams_in(dir, &["ac", "--netlist", deck, "--probe", "v(d)"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| {
            let cols: Vec<f64> = line.split(',').map(|c| c.parse().unwrap()).collect();
            (cols[0], cols[3])
        })
        .collect()
}

#[test]
fn actimes_frozen_state_ac_matches_dc_biased_ac_at_each_settled_state() {
    let dir = actimes_dir("match");
    let out = zams_in(
        &dir,
        &[
            "sim",
            "--netlist",
            "sw.sp",
            "--probe",
            "v(d)",
            "--actimes",
            "1.9m,3.9m",
        ],
    );
    assert_eq!(
        out.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let tables = actimes_tables(&String::from_utf8(out.stdout).unwrap());
    assert_eq!(tables.len(), 2);
    for (table, deck) in tables.iter().zip(["dc1.sp", "dc3.sp"]) {
        let reference = dc_biased_ac(&dir, deck);
        assert_eq!(table.len(), reference.len(), "{deck}");
        for (&(f, m), &(rf, rm)) in table.iter().zip(&reference) {
            assert!((f - rf).abs() <= 1e-12 * rf, "{deck}: {f} vs {rf}");
            assert!((m - rm).abs() <= 1e-9 * rm, "{deck} at {f} Hz: {m} vs {rm}");
        }
    }
    // The two snapshots are genuinely different small-signal states:
    // low-frequency gain Rb || rd drops about sixfold and the pole moves up.
    let (g1, g2) = (tables[0][0].1, tables[1][0].1);
    assert!(g1 > 60. && g1 < 70. && g2 > 10. && g2 < 12., "{g1} {g2}");
    let cutoff = |t: &[(f64, f64)]| {
        t.iter()
            .find(|&&(_, m)| m < t[0].1 / std::f64::consts::SQRT_2)
            .unwrap()
            .0
    };
    assert!(cutoff(&tables[1]) > 3. * cutoff(&tables[0]));

    let out = zams_in(
        &dir,
        &[
            "--json",
            "sim",
            "--netlist",
            "sw.sp",
            "--probe",
            "v(d)",
            "--actimes",
            "1.9m,3.9m",
        ],
    );
    assert_eq!(out.status.code(), Some(0));
    let doc = String::from_utf8(out.stdout).unwrap();
    assert!(doc.contains(r#""schema":"zams.result/3""#), "{doc}");
    assert!(doc.contains(r#""actimes":{"reason_code":"PASS""#), "{doc}");
    assert_eq!(doc.matches(r#""time_s":"#).count(), 2, "{doc}");
    assert!(doc.contains(r#""settlement":{"dv":"#), "{doc}");
    assert!(doc.contains(r#""ac":{"columns":["frequency","mag(v(d))","phase_deg(v(d))"]"#));
}

#[test]
fn actimes_slewing_snapshot_fails_closed_unsettled() {
    let dir = actimes_dir("slew");
    // 2.005 ms is mid-ramp on the bias source.
    let args = [
        "sim",
        "--netlist",
        "sw.sp",
        "--probe",
        "v(d)",
        "--actimes",
        "1.9m,2.005m",
    ];
    let out = zams_in(&dir, &args);
    assert_eq!(out.status.code(), Some(5));
    assert!(String::from_utf8_lossy(&out.stderr).contains("ACTIMES_UNSETTLED"));
    let stdout = String::from_utf8(out.stdout).unwrap();
    // Only the settled snapshot carries an AC table.
    assert_eq!(stdout.matches("frequency,").count(), 1, "{stdout}");
    assert!(stdout.contains("t=2.005e-3 reason_code=ACTIMES_UNSETTLED"));

    let mut json = vec!["--json"];
    json.extend(args);
    let out = zams_in(&dir, &json);
    assert_eq!(out.status.code(), Some(5));
    let doc = String::from_utf8(out.stdout).unwrap();
    assert!(
        doc.contains(r#""reason_code":"ACTIMES_UNSETTLED""#),
        "{doc}"
    );
    assert!(doc.contains(r#""code":"ACTIMES_UNSETTLED""#), "{doc}");
    assert!(doc.contains(r#""reason_code":"ACTIMES_UNSETTLED","settlement""#));
    assert!(doc.contains(r#""ac":null"#), "{doc}");
}

fn frozen_deck(file: &str, deck: &str, times: &str, exit: i32) -> String {
    let dir = actimes_dir(file);
    std::fs::write(dir.join(file), deck).unwrap();
    let out = zams_in(
        &dir,
        &[
            "sim",
            "--netlist",
            file,
            "--probe",
            "v(out)",
            "--actimes",
            times,
        ],
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert_eq!(
        out.status.code(),
        Some(exit),
        "{stdout}\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    stdout
}

#[test]
fn actimes_rejects_resistive_ramp_even_on_tiny_landing() {
    let stdout = frozen_deck(
        "ramp.sp",
        "ramp
V1 out 0 PWL(0 0 10u 1) AC 1
R1 out 0 1k
.tran 10n 10u
.ac lin 1 1k 1k
.end
",
        "3u,3.000000001u",
        5,
    );
    // Only 100 pV and 0.1 pA separate these accepted endpoints.
    assert_eq!(
        stdout.matches("reason_code=ACTIMES_UNSETTLED").count(),
        2,
        "{stdout}"
    );
    assert!(!stdout.contains("frequency,"));
}

#[test]
fn actimes_detects_current_growth_below_recapture_thresholds() {
    // Voltage is pinned. Current starts moving from rest by just 0.1 pA
    // per print interval, so only the independent growth gate can trip.
    let stdout = frozen_deck(
        "growth.sp",
        "current growth
V1 out 0 DC 0 AC 1
I1 0 out PWL(0 0 3u 0 4u 10p)
.tran 10n 5u
.ac lin 1 1k 1k
.end
",
        "3u,3.001u",
        5,
    );
    assert_eq!(stdout.matches("reason_code=PASS").count(), 1, "{stdout}");
    assert!(stdout.contains("g2_growth=inf"), "{stdout}");
}

#[test]
fn actimes_keeps_ac_derivatives_of_ideal_source_nodes() {
    for (source, law, scale) in [
        ("DC 1", "0 out I={1n*ddt(v(a))}", 1.),
        ("DC 0 PWL(0 0 1n 1)", "0 out I={1n*ddt(v(a))}", 1.),
        ("DC 1", "out 0 V={1u*ddt(v(a))}", 1.),
        ("DC 1", "0 out I={1n*ddt(v(a)*v(a))}", 2.),
    ] {
        let deck = format!(
            "* derivative
V1 a 0 {source} AC 1
B1 {law}
R1 out 0 1k
.ac lin 1 100k 100k
.tran 1n 100n
.end
"
        );
        let stdout = frozen_deck("derivative.sp", &deck, "50n", 0);
        let gain = actimes_tables(&stdout)[0][0].1;
        let expected = scale * std::f64::consts::TAU * 1e5 * 1e-6;
        assert!((gain - expected).abs() < 1e-10, "{deck}\n{stdout}");
        let phase: f64 = stdout.trim().rsplit_once(',').unwrap().1.parse().unwrap();
        assert!((phase - 90.).abs() < 1e-10, "{deck}\n{stdout}");
    }
}

#[test]
fn actimes_recaptures_held_waveform_over_explicit_dc() {
    let stdout = frozen_deck(
        "held.sp",
        "ramp
V1 out 0 DC 0 PWL(0 0 1u 1) AC 1
R1 out 0 1k
.tran 10n 10u
.ac lin 1 1k 1k
.end
",
        "3u",
        0,
    );
    assert_eq!(actimes_tables(&stdout)[0], [(1000., 1.)]);
}

#[test]
fn actimes_retains_on_state_inside_hysteresis_band() {
    let stdout = frozen_deck(
        "switch.sp",
        "switch
Vin in 0 DC 0 AC 1
Vgate gate 0 PWL(0 0 1u 2 2u 1)
S1 in out gate 0 contact
.model contact sw(ron=1k roff=1meg vt=1 vh=0.25)
R1 out 0 1k
.tran 10n 5u
.ac lin 1 1k 1k
.end
",
        "3u",
        0,
    );
    // Zero DC drive makes either switch position a DC equilibrium.
    // Only the retained ON state gives the 1k / (1k + 1k) AC divider.
    let gain = actimes_tables(&stdout)[0][0].1;
    assert!((gain - 0.5).abs() < 1e-10, "{stdout}");
}

#[test]
fn actimes_uses_spectre_explicit_frequencies() {
    let stdout = frozen_deck(
        "grid.scs",
        "simulator lang=spectre
vin (out 0) vsource dc=1 mag=1
r1 (out 0) resistor r=1k
run tran stop=5u step=10n
scan ac values=[100 1234 10k]
",
        "3u",
        0,
    );
    assert_eq!(
        actimes_tables(&stdout)[0],
        [(100., 1.), (1234., 1.), (10000., 1.)]
    );
}

#[test]
fn actimes_starts_from_capacitor_ic_with_uic() {
    let stdout = frozen_deck(
        "uic.sp",
        "UIC capacitor
I1 0 out dc 0 ac 1
R1 out 0 1k
C1 out 0 1n IC=1
.tran 10n 5u UIC
.ac lin 1 1k 1k
.end
",
        "0",
        5,
    );
    assert!(stdout.contains("reason_code=ACTIMES_UNSETTLED"), "{stdout}");
}

#[test]
fn actimes_out_of_order_or_out_of_range_is_invalid_range() {
    let dir = actimes_dir("range");
    for times in ["2m,1m", "1m,1m", "5m", "-1m", ","] {
        let out = zams_in(
            &dir,
            &[
                "sim",
                "--netlist",
                "sw.sp",
                "--probe",
                "v(d)",
                "--actimes",
                times,
            ],
        );
        assert_eq!(out.status.code(), Some(3), "{times}");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("ACTIMES_INVALID_RANGE"),
            "{times}: {stderr}"
        );
    }
}

#[test]
fn actimes_syntax_and_flag_errors_are_usage() {
    let dir = actimes_dir("usage");
    let too_many = vec!["1u"; 65].join(",");
    for extra in [
        &["--actimes", "1m,,2m"][..],
        &["--actimes", "abc"],
        &["--actimes", too_many.as_str()],
        &["--actimes", "1m", "--wave-out", "x.zwf"],
    ] {
        let mut args = vec!["sim", "--netlist", "sw.sp", "--probe", "v(d)"];
        args.extend(extra);
        let out = zams_in(&dir, &args);
        assert_eq!(out.status.code(), Some(2), "{extra:?}");
    }
    let out = zams_in(&dir, &["sim", "--netlist", "sw.sp", "--actimes", "1m"]);
    assert_eq!(out.status.code(), Some(2), "missing --probe");
}
