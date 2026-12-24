//! Tests for the SI mask and compliance verdicts and for `zams check si`.
//!
//! `check::si` is private to the CLI binary, so the unit tests include it
//! directly through a `#[path]` attribute. The CLI tests run the binary.

#[path = "../../src/check/si.rs"]
mod si;
#[path = "../support/char28.rs"]
mod support;

use si::{check_interval, fold_exit, Finding, Interval, Mask, SiBatch, Verdict};
use support::Case;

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

/// Run `zams check si si.json` on `text` in a fresh directory.
fn check_si(text: &str, flags: &[&str]) -> std::process::Output {
    let dir = Case::new();
    std::fs::write(dir.0.join("si.json"), text).unwrap();
    zams(&dir, &[&["check", "si", "si.json"], flags].concat())
}

fn zams(dir: &Case, args: &[&str]) -> std::process::Output {
    std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir.0)
        .args(args)
        .output()
        .unwrap()
}

/// Require one well-formed `zams.result/2` document that matches the exit code.
fn result_v2(out: &std::process::Output, code: i32, status: &str) -> String {
    let text = String::from_utf8(out.stdout.clone()).unwrap();
    assert_eq!(out.status.code(), Some(code), "{text}");
    let mut json = zams_cli::cosim_config::reader::Json::new(&text, "result");
    json.skip_value(16).unwrap();
    assert!(json.rest().is_empty(), "{text}");
    for field in [
        r#""schema":"zams.result/2","command":"check""#.to_owned(),
        format!(r#""status":"{status}","exit_code":{code},"#),
    ] {
        assert!(text.contains(&field), "missing {field} in {text}");
    }
    text
}

fn eye(interval: &str) -> String {
    format!(
        r#"{{"schema_version":1,"measurements":[
        {{"metric":"tdr","interval":[48.5,51.5],"mask":{{"lower":45,"upper":55}}}},
        {{"name":"rx","metric":"eye_height","interval":{interval},"mask":{{"lower":0.25}}}}]}}"#
    )
}

#[test]
fn cli_help_documents_check_si() {
    let dir = Case::new();
    let out = zams(&dir, &["check", "si", "--help"]);
    assert_eq!(out.status.code(), Some(0));
    let help = String::from_utf8(out.stdout).unwrap();
    assert!(help.contains("zams check si FILE.json [--json]"), "{help}");
    assert_eq!(
        help.as_bytes(),
        zams(&dir, &["check", "--help"]).stdout.as_slice()
    );
}

#[test]
fn cli_pass_exits_zero_with_result_v2() {
    let text = result_v2(&check_si(&eye("[0.5,0.75]"), &["--json"]), 0, "PASS");
    for field in [
        r#""failed":0"#,
        r#""inconclusive":0"#,
        r#""passed":2"#,
        r#""total":2"#,
        r#"{"interval":[0.5,0.75],"mask":{"lower":0.25,"upper":null},"name":"rx","status":"pass","unit":"V"}"#,
        r#""name":"rx","kind":"si","status":"PASS","binding":true,"value":0.5,"unit":"V","min":0.25,"max":null,"margin":0.25"#,
        r#""diagnostics":[]"#,
    ] {
        assert!(text.contains(field), "missing {field} in {text}");
    }
    let plain = check_si(&eye("[0.5,0.75]"), &[]);
    assert_eq!(plain.status.code(), Some(0));
    assert_eq!(
        String::from_utf8(plain.stdout).unwrap(),
        "PASS tdr\nPASS rx\nPASS: 2 of 2 passed\n"
    );
}

#[test]
fn cli_fail_exits_one_with_diagnostic() {
    let text = result_v2(&check_si(&eye("[0.0625,0.125]"), &["--json"]), 1, "FAIL");
    for field in [
        r#""code":"SI_MASK_VIOLATION","severity":"error","file":"si.json""#,
        r#""object":"rx""#,
        r#""value":0.0625,"unit":"V","min":0.25,"max":null,"margin":-0.1875"#,
        "is outside mask [2.5e-1, inf] V",
    ] {
        assert!(text.contains(field), "missing {field} in {text}");
    }
    let plain = check_si(&eye("[0.0625,0.125]"), &[]);
    assert_eq!(plain.status.code(), Some(1));
    let plain = String::from_utf8(plain.stdout).unwrap();
    assert!(plain.contains("FAIL rx [6.25e-2, 1.25e-1] V"), "{plain}");
    assert!(plain.ends_with("FAIL: 1 of 2 passed\n"), "{plain}");
}

#[test]
fn cli_straddling_interval_exits_five() {
    let out = check_si(&eye("[0.125,0.5]"), &["--json"]);
    let text = result_v2(&out, 5, "INCONCLUSIVE");
    assert!(text.contains(r#""code":"SI_MASK_STRADDLED""#), "{text}");
}

#[test]
fn cli_usage_errors_exit_two() {
    let dir = Case::new();
    std::fs::write(dir.0.join("si.json"), eye("[0.5,0.75]")).unwrap();
    for args in [
        &["check", "si", "--json"][..],
        &["check", "si", "si.json", "--bogus", "--json"],
        &["check", "si", "si.json", "si.json", "--json"],
        &["check", "si", "si.json", "--erc", "--json"],
    ] {
        let text = result_v2(&zams(&dir, args), 2, "ERROR");
        assert!(text.contains(r#""code":"USAGE""#), "{args:?}: {text}");
    }
}

#[test]
fn cli_invalid_input_exits_three() {
    let missing = zams(&Case::new(), &["check", "si", "none.json", "--json"]);
    result_v2(&missing, 3, "ERROR");
    let entry = |body: &str| format!(r#"{{"schema_version":1,"measurements":[{body}]}}"#);
    let tdr = r#"{"metric":"tdr","interval":[1,2],"mask":{"upper":3}}"#;
    for (text, reason) in [
        ("{".to_owned(), "SI measurements"),
        (format!(r#"{{"measurements":[{tdr}]}}"#), "schema_version"),
        (entry(tdr).replace(":1,\"m", ":2,\"m"), "schema_version"),
        (entry(""), "nonempty measurements"),
        (entry(&format!("{tdr},{tdr}")), "duplicate measurement name"),
        (entry(&tdr.replace("tdr", "vswr")), "unknown SI metric"),
        (entry(&tdr.replace("[1,2]", "[2,1]")), "inverted interval"),
        (entry(&tdr.replace("[1,2]", "[1]")), "[lo, hi]"),
        (
            entry(&tdr.replace(r#""upper":3"#, "")),
            "lower and/or upper",
        ),
        (
            entry(&tdr.replace(r#""upper":3"#, r#""lower":4,"upper":3"#)),
            "inverted mask",
        ),
    ] {
        let out = result_v2(&check_si(&text, &["--json"]), 3, "ERROR");
        assert!(out.contains(reason), "missing {reason} in {out}");
        assert!(out.contains(r#""code":"INPUT""#), "{out}");
    }
}

#[test]
fn cli_positional_deck_named_si_still_checks_the_deck() {
    let dir = Case::new();
    let deck = "RC\nV1 in 0 PULSE(0 1 0 1n 1n 1u 2u)\nR1 in out 1k\nC1 out 0 1n\n.tran 10n 100n\n.print tran v(out)\n.end\n";
    std::fs::write(dir.0.join("si"), deck).unwrap();
    let positional = zams(&dir, &["check", "si", "--json"]);
    let text = String::from_utf8(positional.stdout.clone()).unwrap();
    assert!(!text.contains(r#""code":"USAGE""#), "{text}");
    assert!(
        text.contains(r#""cases":[{"name":"si","status":"COMPLETED""#),
        "{text}"
    );
    let explicit = zams(&dir, &["check", "--netlist", "si", "--json"]);
    assert_eq!(positional.status.code(), explicit.status.code(), "{text}");
    // A second positional still selects the SI subcommand unambiguously.
    std::fs::write(dir.0.join("si.json"), eye("[0.5,0.75]")).unwrap();
    for args in [
        &["check", "si", "si.json", "--json"][..],
        &["check", "si", "--json", "si.json"],
    ] {
        let text = result_v2(&zams(&dir, args), 0, "PASS");
        assert!(text.contains(r#""kind":"si""#), "{args:?}: {text}");
    }
    let help = zams(&dir, &["check", "si", "--help"]);
    assert_eq!(help.status.code(), Some(0));
    assert!(String::from_utf8(help.stdout)
        .unwrap()
        .contains("zams check si FILE.json [--json]"));
}

#[test]
fn cli_rejects_non_regular_and_oversized_si_files() {
    let dir = Case::new();
    std::fs::create_dir(dir.0.join("dir.json")).unwrap();
    let text = result_v2(
        &zams(&dir, &["check", "si", "dir.json", "--json"]),
        3,
        "ERROR",
    );
    assert!(text.contains("not a regular file: dir.json"), "{text}");
    let big = std::fs::File::create(dir.0.join("big.json")).unwrap();
    big.set_len(64 * 1024 * 1024 + 1).unwrap();
    let text = result_v2(
        &zams(&dir, &["check", "si", "big.json", "--json"]),
        3,
        "ERROR",
    );
    assert!(
        text.contains("cannot read big.json: file exceeds"),
        "{text}"
    );
}

#[test]
fn cli_rejects_control_characters_in_measurement_names() {
    let body = r#"{"schema_version":1,"measurements":[{"name":"rx\u0007","metric":"tdr","interval":[1,2],"mask":{"upper":3}}]}"#;
    let out = result_v2(&check_si(body, &["--json"]), 3, "ERROR");
    assert!(out.contains("without control characters"), "{out}");
    assert!(
        out.contains("si.json: "),
        "parse error names the file: {out}"
    );
}
