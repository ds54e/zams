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

/// Require one well-formed `zams.result/3` document that matches the exit code.
fn result_v2(out: &std::process::Output, code: i32, status: &str) -> String {
    let text = String::from_utf8(out.stdout.clone()).unwrap();
    assert_eq!(out.status.code(), Some(code), "{text}");
    let mut json = zams_cli::cosim_config::reader::Json::new(&text, "result");
    json.skip_value(16).unwrap();
    assert!(json.rest().is_empty(), "{text}");
    for field in [
        r#""schema":"zams.result/3""#.to_owned(),
        r#""command":"check""#.to_owned(),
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

/// Time constant of the shunt capacitor in the generated channels.
const TAU: f64 = 20e-12;
/// Unit interval of three time constants, so a bit settles to 1 - exp(-3).
const UI: f64 = 60e-12;

/// Write `pairs` coupled copies of a shunt-C line with ports (in, out) per
/// line. `own` scales each line and `cross` its coupling to the other one.
fn write_channel(dir: &Case, name: &str, pairs: usize, own: f64, cross: f64) {
    use std::fmt::Write as _;
    let n = 2 * pairs;
    let mut text = String::from("# HZ S RI R 50\n");
    for i in 0..=100 {
        let hz = i as f64 * 0.5e9;
        let x = std::f64::consts::TAU * hz * TAU;
        let d = 1. + x * x;
        // S21 = 1/(1+jx) and S11 = -jx/(1+jx).
        let (thru, refl) = ((1. / d, -x / d), (-x * x / d, -x / d));
        write!(text, "{hz:e}").unwrap();
        for row in 0..n {
            for col in 0..n {
                let (re, im) = if row % 2 == col % 2 { refl } else { thru };
                let gain = if row / 2 == col / 2 { own } else { cross };
                write!(text, " {:.17e} {:.17e}", gain * re, gain * im).unwrap();
            }
            if n > 2 {
                text.push('\n');
            }
        }
        if n == 2 {
            text.push('\n');
        }
    }
    std::fs::write(dir.0.join(name), text).unwrap();
}

/// Grade `fields` after the schema version, from `spec/si.json`.
fn check_channel(dir: &Case, fields: &str, flags: &[&str]) -> std::process::Output {
    std::fs::create_dir_all(dir.0.join("spec")).unwrap();
    let text = format!(r#"{{"schema_version":1,{fields}}}"#);
    std::fs::write(dir.0.join("spec/si.json"), text).unwrap();
    zams(
        dir,
        &[&["check", "si", "spec/si.json", "--json"], flags].concat(),
    )
}

/// Interval of the finding called `name`.
fn finding(text: &str, name: &str) -> (f64, f64) {
    let end = text.find(&format!(r#","name":"{name}","status""#)).unwrap();
    let start = text[..end].rfind(r#"{"interval":["#).unwrap() + 13;
    let body = &text[start..];
    let (lo, hi) = body[..body.find(']').unwrap()].split_once(',').unwrap();
    (lo.parse().unwrap(), hi.parse().unwrap())
}

/// Require a narrow interval centered on `exact`.
fn assert_exact(text: &str, name: &str, exact: f64, width: f64) {
    let (lo, hi) = finding(text, name);
    assert!(lo < exact && exact < hi, "{name}: {exact} in [{lo}, {hi}]");
    assert!(hi - lo < width, "{name}: [{lo}, {hi}]");
    let center = (lo + hi) / 2.;
    assert!(
        (center - exact).abs() < 1e-3 * width,
        "{name}: {center} vs {exact}"
    );
}

fn loss_db(x: f64) -> f64 {
    10. * (1. + x * x).log10()
}

#[test]
fn channel_masks_match_the_analytic_low_pass() {
    let dir = Case::new();
    write_channel(&dir, "lp.s2p", 1, 1., 0.);
    let spec = format!(
        r#""channel":"../lp.s2p","ui_s":{UI:e},"masks":{{
        "il_nyquist_db":{{"upper":4}},"rl_nyquist_db":{{"lower":2}},
        "il_db":[{{"hz":2e9,"upper":1}}],
        "pulse_peak_v":{{"lower":0.9,"upper":1}},"eye_height_v":{{"lower":0.85}}}}"#
    );
    let text = result_v2(&check_channel(&dir, &spec, &[]), 0, "PASS");
    let x = std::f64::consts::PI / UI * TAU;
    assert_exact(&text, "il_nyquist_db", loss_db(x), 0.05);
    assert_exact(&text, "rl_nyquist_db", loss_db(1. / x), 0.05);
    let x = std::f64::consts::TAU * 2e9 * TAU;
    assert_exact(&text, "il_db@2e9", loss_db(x), 0.05);
    // h0 = 1 - exp(-3) and h_k = h0 exp(-3k), so the ISI sums to exp(-3).
    let isi = (-UI / TAU).exp();
    assert_exact(&text, "pulse_peak_v", 1. - isi, 0.01);
    assert_exact(&text, "eye_height_v", 1. - 2. * isi, 0.03);
    assert!(text.contains(r#""channel":{"path":"#), "{text}");
}

#[test]
fn channel_finite_rise_matches_the_analytic_eye() {
    let dir = Case::new();
    write_channel(&dir, "lp.s2p", 1, 1., 0.);
    let spec = format!(
        r#""channel":"../lp.s2p","ui_s":{UI:e},"rise_s":2e-11,
        "limits":{{"pulse_peak_v":{{"lower":0.8}},"eye_height_v":{{"lower":0.7}}}}"#
    );
    let text = result_v2(&check_channel(&dir, &spec, &[]), 0, "PASS");
    // With a rise of one time constant and a bit of three, the response
    // still rises after the falling edge starts at u = 3. The peak is where
    // the output equals the falling input.
    let settle = |u: f64| 1. - (std::f64::consts::E - 1.) * (-u).exp();
    let fall = |v: f64| v - 1. + (-v).exp();
    let (mut lo, mut hi) = (0., 1.);
    for _ in 0..80 {
        let v = (lo + hi) / 2.;
        if settle(3. + v) - fall(v) < 1. - v {
            lo = v;
        } else {
            hi = v;
        }
    }
    let peak = settle(3. + lo) - fall(lo);
    // Sampling phase is `lo` time constants past the edge. The cursor before
    // it sees only the partial rise, and the ones after it decay by exp(-3).
    let pre = fall(lo);
    let post = settle(6. + lo) - settle(3. + lo);
    let isi = pre + post / (1. - (-3_f64).exp());
    assert_exact(&text, "pulse_peak_v", peak, 0.01);
    assert_exact(&text, "eye_height_v", peak - isi, 0.03);
}

#[test]
fn channel_tight_masks_fail_and_edges_are_inconclusive() {
    let dir = Case::new();
    write_channel(&dir, "lp.s2p", 1, 1., 0.);
    let run = |mask: &str| {
        let spec = format!(r#""channel":"../lp.s2p","ui_s":{UI:e},"masks":{{{mask}}}"#);
        check_channel(&dir, &spec, &[])
    };
    for mask in [
        r#""eye_height_v":{"lower":0.95}"#,
        r#""il_nyquist_db":{"upper":1},"eye_height_v":{"lower":0.5}"#,
    ] {
        let text = result_v2(&run(mask), 1, "FAIL");
        assert!(text.contains(r#""code":"SI_MASK_VIOLATION""#), "{text}");
    }
    let exact = 1. - 2. * (-UI / TAU).exp();
    let text = result_v2(
        &run(&format!(r#""eye_height_v":{{"lower":{exact}}}"#)),
        5,
        "INCONCLUSIVE",
    );
    assert!(text.contains(r#""code":"SI_MASK_STRADDLED""#), "{text}");
}

#[test]
fn channel_voltage_masks_scale_each_path_by_its_port_impedances() {
    let dir = Case::new();
    // Flat S21 = 0.8 and S23 = 0.2. The two 1 V launches have different
    // reference impedances, so the receiver sees 0.8 * 2 and 0.2 / 2 V.
    let matrix = "0 0 .8 0 0 0\n.8 0 0 0 .2 0\n0 0 .2 0 0 0";
    std::fs::write(
        dir.0.join("link.s3p"),
        format!("# Hz S RI R 50 200 800\n0 {matrix}\n5e9 {matrix}\n"),
    )
    .unwrap();
    let spec = r#""channel":"../link.s3p","bit_rate_hz":1e10,"aggressors":[[2,3]],
        "masks":{"pulse_peak_v":{"upper":1.2},"eye_height_v":{"lower":0.5},
        "il_nyquist_db":{"upper":3}}"#;
    let text = result_v2(&check_channel(&dir, spec, &[]), 1, "FAIL");
    assert_exact(&text, "pulse_peak_v", 1.6, 0.01);
    assert_exact(&text, "eye_height_v", 1.5, 0.01);
    assert_exact(&text, "il_nyquist_db", -20. * 0.8_f64.log10(), 0.05);
    // The fit uncertainty scales with the pulse, too.
    let (lo, hi) = finding(&text, "pulse_peak_v");
    assert!(hi - lo >= 2. * 1.6 * 1e-3);
}

#[test]
fn channel_crosstalk_closes_the_eye() {
    let dir = Case::new();
    let (own, cross) = (0.8, 0.15);
    write_channel(&dir, "pair.s4p", 2, own, cross);
    let run = |aggressors: &str, xtalk: &str| {
        let spec = format!(
            r#""channel":"../pair.s4p","ui_s":{UI:e},{aggressors}
            "masks":{{{xtalk}"eye_height_v":{{"lower":0.65}}}}"#
        );
        check_channel(&dir, &spec, &[])
    };
    let open = own * (1. - 2. * (-UI / TAU).exp());
    let text = result_v2(&run("", ""), 0, "PASS");
    assert_exact(&text, "eye_height_v", open, 0.03);
    // All aggressor cursors are positive and sum to its DC gain.
    let xtalk = r#""xtalk_nyquist_db":{"upper":-10},"#;
    let text = result_v2(&run(r#""aggressors":[[2,3]],"#, xtalk), 1, "FAIL");
    assert_exact(&text, "eye_height_v", open - cross, 0.03);
    let x = std::f64::consts::PI / UI * TAU;
    let gain = 20. * cross.log10() - loss_db(x);
    assert_exact(&text, "xtalk_nyquist_db[2,3]", gain, 0.05);
    assert!(text.contains(r#""failed":1"#), "{text}");
}

#[test]
fn channel_voltage_uses_each_paths_port_references() {
    let dir = Case::new();
    let (own, cross) = (0.8, 0.15);
    write_channel(&dir, "pair.s4p", 2, own, cross);
    let file = dir.0.join("pair.s4p");
    let data = std::fs::read_to_string(&file).unwrap();
    let spec = format!(
        r#""channel":"../pair.s4p","ui_s":{UI:e},"aggressors":[[2,3]],
        "masks":{{"pulse_peak_v":{{"upper":1.2}},"eye_height_v":{{"lower":0}},
        "il_nyquist_db":{{"upper":10}},"xtalk_nyquist_db":{{"upper":-10}}}}"#
    );
    let equal = result_v2(&check_channel(&dir, &spec, &[]), 0, "PASS");
    // Double the victim voltage and halve the aggressor voltage.
    std::fs::write(&file, data.replacen("R 50", "R 25 100 400 50", 1)).unwrap();
    let text = result_v2(&check_channel(&dir, &spec, &[]), 1, "FAIL");
    let (lo, hi) = finding(&equal, "pulse_peak_v");
    assert_eq!(finding(&text, "pulse_peak_v"), (2. * lo, 2. * hi));
    let open = 2. * own * (1. - 2. * (-UI / TAU).exp()) - 0.5 * cross;
    assert_exact(&text, "eye_height_v", open, 0.06);
    for metric in ["il_nyquist_db", "xtalk_nyquist_db[2,3]"] {
        assert_eq!(finding(&equal, metric), finding(&text, metric));
    }
}

#[test]
fn channel_flag_overrides_the_document() {
    let dir = Case::new();
    write_channel(&dir, "lp.s2p", 1, 1., 0.);
    let masks = format!(r#""ui_s":{UI:e},"masks":{{"eye_height_v":{{"lower":0.5}}}}"#);
    let flag = ["--channel", "lp.s2p"];
    result_v2(&check_channel(&dir, &masks, &flag), 0, "PASS");
    let both = format!(r#""channel":"none.s2p",{masks}"#);
    result_v2(&check_channel(&dir, &both, &flag), 0, "PASS");
    // A deck called `si` does not capture the channel form.
    std::fs::write(dir.0.join("si"), "deck\n.end\n").unwrap();
    result_v2(&check_channel(&dir, &masks, &flag), 0, "PASS");
    // Supplied measurements are graded next to the channel.
    let mixed = format!(
        r#"{masks},"measurements":[{{"metric":"tdr","interval":[49,51],"mask":{{"upper":55}}}}]"#
    );
    let text = result_v2(&check_channel(&dir, &mixed, &flag), 0, "PASS");
    assert!(text.contains(r#""total":2"#), "{text}");
    result_v2(&check_channel(&dir, &masks, &["--channel"]), 2, "ERROR");
}

#[test]
fn channel_bad_inputs_exit_three() {
    let dir = Case::new();
    write_channel(&dir, "lp.s2p", 1, 1., 0.);
    std::fs::write(dir.0.join("bad.s2p"), "# HZ S RI R 50\n0 nope\n").unwrap();
    std::fs::create_dir(dir.0.join("dir.s2p")).unwrap();
    let good = format!(
        r#""channel":"../lp.s2p","ui_s":{UI:e},"masks":{{"eye_height_v":{{"lower":0.5}}}}"#
    );
    let cases = vec![
        (good.replace("lp.s2p", "none.s2p"), "none.s2p"),
        (good.replace("lp.s2p", "dir.s2p"), "expected a regular file"),
        (good.replace("lp.s2p", "bad.s2p"), "bad.s2p"),
        (
            good.replace("lp.s2p", "lp.txt"),
            "expected .s1p through .s64p",
        ),
        (
            format!(r#"{good},"thru":[3,1]"#),
            "[3,1] is outside the 2-port",
        ),
        (format!(r#"{good},"thru":[0,1]"#), "one-based port number"),
        (
            format!(r#"{good},"aggressors":[[2,9]]"#),
            "[2,9] is outside",
        ),
        (format!(r#"{good},"aggressors":[[2,1]]"#), "repeats a path"),
        (
            format!(r#"{good},"bit_rate_hz":1e10"#),
            "either bit_rate_hz or ui_s",
        ),
        (
            good.replace("\"ui_s\":6e-11,", ""),
            "require bit_rate_hz or ui_s",
        ),
        (
            good.replace("eye_height_v", "eye_v"),
            "unknown channel mask",
        ),
        (
            good.replace("eye_height_v", "xtalk_nyquist_db"),
            "require aggressors",
        ),
        (
            good.replace(r#""eye_height_v":{"#, r#""il_db":[{"hz":9e10,"#)
                .replace("0.5}", "0.5}]"),
            "outside the measured band",
        ),
        (
            r#""channel":"../lp.s2p""#.to_owned(),
            "channel requires masks",
        ),
    ];
    #[cfg(unix)]
    let cases = {
        let status = std::process::Command::new("mkfifo")
            .arg(dir.0.join("fifo.s2p"))
            .status()
            .unwrap();
        assert!(status.success());
        let mut cases = cases;
        cases.push((
            good.replace("lp.s2p", "fifo.s2p"),
            "expected a regular file",
        ));
        cases
    };
    for (spec, reason) in cases {
        let out = result_v2(&check_channel(&dir, &spec, &[]), 3, "ERROR");
        assert!(out.contains(reason), "missing {reason} in {out}");
        assert!(out.contains(r#""code":"INPUT""#), "{out}");
    }
}

#[test]
fn channel_negative_coupling_and_cursor_uncertainty() {
    let dir = Case::new();
    write_channel(&dir, "pair.s4p", 2, 0.8, -0.15);
    let spec = format!(
        r#""channel":"../pair.s4p","ui_s":{UI:e},"aggressors":[[2,3]],
        "masks":{{"eye_height_v":{{"lower":0.65}},"xtalk_nyquist_db":{{"upper":-10}}}}"#
    );
    let out = result_v2(&check_channel(&dir, &spec, &[]), 1, "FAIL");
    assert_exact(
        &out,
        "eye_height_v",
        0.8 * (1. - 2. * (-UI / TAU).exp()) - 0.15,
        0.03,
    );
    let gain = 20. * 0.15_f64.log10() - loss_db(std::f64::consts::PI / UI * TAU);
    assert_exact(&out, "xtalk_nyquist_db[2,3]", gain, 0.05);
    let (lo, hi) = finding(&out, "eye_height_v");
    // Each path has at least six cursors before the 1 nV tail cutoff.
    let rms = ((0..=100)
        .map(|i| 1. / (1. + (std::f64::consts::TAU * i as f64 * 0.5e9 * TAU).powi(2)))
        .sum::<f64>()
        / 101.)
        .sqrt();
    let alias = (2. + 1. + 0.5 + 1. / 3.) * std::f64::consts::FRAC_2_PI;
    assert!(hi - lo >= 2. * 6_f64.sqrt() * alias * 0.001 * rms * 0.95);
}

#[test]
fn channel_zero_gain_and_time_band_checks() {
    let dir = Case::new();
    write_channel(&dir, "lp.s2p", 1, 1., 0.);
    let spec = r#""channel":"../lp.s2p","masks":{"rl_db":[{"hz":0,"lower":30}]}"#;
    let out = result_v2(&check_channel(&dir, spec, &[]), 0, "PASS");
    let (lo, hi) = finding(&out, "rl_db@0e0");
    assert!(lo.is_finite() && hi.is_finite() && hi > 6000.);
    for metric in ["eye_height_v", "pulse_peak_v"] {
        let spec = format!(
            r#""channel":"../lp.s2p","bit_rate_hz":1.1e11,"masks":{{"{metric}":{{"lower":0}}}}"#
        );
        let out = result_v2(&check_channel(&dir, &spec, &[]), 3, "ERROR");
        assert!(out.contains("outside the measured band"));
    }
    std::fs::File::create(dir.0.join("big.s2p"))
        .unwrap()
        .set_len(256 * 1024 * 1024 + 1)
        .unwrap();
    let out = result_v2(
        &check_channel(&dir, spec, &["--channel", "big.s2p"]),
        3,
        "ERROR",
    );
    assert!(out.contains("file exceeds"));
}

#[test]
fn channel_dc_projection_is_included_in_the_error() {
    let dir = Case::new();
    std::fs::write(
        dir.0.join("dc.s2p"),
        "# HZ S RI R 50\n0 0 0.01 0.5 0 0.25 0 0.1 0\n",
    )
    .unwrap();
    let spec = r#""channel":"../dc.s2p","masks":{"rl_db":[{"hz":0,"lower":50}],"il_db":[{"hz":0,"upper":7}]}"#;
    let run = || result_v2(&check_channel(&dir, spec, &[]), 5, "INCONCLUSIVE");
    let out = run();
    assert_eq!(out, run());
    let (lo, hi) = finding(&out, "rl_db@0e0");
    assert!((lo - 40.).abs() < 1e-10 && hi > 6000.);
    assert_exact(&out, "il_db@0e0", -20. * 0.5_f64.log10(), 0.02);
}
