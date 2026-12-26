use super::*;

const BASELINE: [&str; 2] = ["--baseline-json", "previous.json"];

fn rejected(f: &Fixture, cmd: &mut Command, reason: &str) {
    failure(
        cmd.args(BASELINE)
            .args(["--json", "out.json", "--markdown-out", "out.md"]),
        reason,
    );
    for file in ["out.json", "out.md"] {
        assert!(!f.0.join(file).exists(), "unexpected {file}");
    }
}

#[test]
fn import_deltas_follow_current_order_and_render_a_deterministic_markdown_file() {
    let f = Fixture::new();
    let (a, md) = success(f.imports().args(BUDGET));
    assert!(!a.contains("delta_summary") && !md.contains("A/B Delta Summary"));
    // Reverse the archived results and exercise whitespace, escaped names
    // and an unrelated field that looks like a row.
    let (header, rows) = a.split_once(r#""results":["#).unwrap();
    let (first, last) = rows
        .trim_end()
        .strip_suffix("]}")
        .unwrap()
        .split_once("},{")
        .unwrap();
    let previous = format!(
        r#"{header}"note":{{"workload":"decoy"}},"results" : [
        {{{last},
        {first}}}
    ]}}"#
    )
    .replace(r#""device""#, r#""devi\u0063e""#);
    f.write("previous.json", &previous);
    f.write("other", GOLD);
    let (json, md) = success(f.imports().args(BASELINE));
    assert_eq!(
        success(f.imports().args(BASELINE)),
        (json.clone(), md.clone())
    );
    assert!(json.contains(r#""delta_summary":{"baseline_json":"previous.json","max_regression_pct":null,"max_accuracy_delta_mv":125,"rows":["#));
    assert_eq!(
        json.matches(r#""speedup_pct":null,"regression_pct":null"#)
            .count(),
        2
    );
    assert_eq!(number(&json, "max_abs_mv_delta"), -125.);
    assert_eq!(number(&json, "rms_mv_delta"), -125.);
    assert!((number(&json, "max_crossing_ps_delta") + 0.5).abs() < 1e-12);
    assert!(md.contains("## A/B Delta Summary\n"));
    let table = "| Workload | Case | A ms | B ms | Speedup % | Regression % | Δ max mV | Δ RMS mV | Δ max ps |\n\
                 |---|---|---:|---:|---:|---:|---:|---:|---:|\n\
                 | core | ref | — | — | — | — | 0 | 0 | 0 |\n\
                 | core | device | — | — | — | — | -125.0000 | -125.0000 | -0.5000 |\n";
    assert!(md.ends_with(table), "{md}");
    let output = success(f.imports().args(BASELINE).args([
        "--json",
        "current.json",
        "--markdown-out",
        "delta.md",
    ]));
    assert_eq!(output, (String::new(), String::new()));
    assert_eq!(fs::read_to_string(f.0.join("delta.md")).unwrap(), md);
    assert_eq!(fs::read_to_string(f.0.join("current.json")).unwrap(), json);
    assert_eq!(
        fs::read_to_string(f.0.join("previous.json")).unwrap(),
        previous
    );

    // The new report can become the next baseline. Ignore its old summary.
    let (next, _) = success(f.imports().args(["--baseline-json", "current.json"]));
    assert_eq!(number(&next, "max_accuracy_delta_mv"), 0.);
    assert_eq!(next.matches("delta_summary").count(), 1);
}

#[test]
fn no_crossings_remain_null_and_the_current_accuracy_limits_still_apply() {
    let f = Fixture::new();
    for name in ["gold", "other"] {
        f.write(name, "time,v(out)\n0,0\n1,0\n");
    }
    let (a, _) = success(&mut f.imports());
    f.write("previous.json", a);
    f.write("other", "time,v(out)\n0,0.125\n1,0.125\n");
    rejected(&f, &mut f.imports(), "max mV");
    let (b, md) = success(
        f.imports()
            .args(BASELINE)
            .args(["--max-mv", "125", "--rms-mv", "125"]),
    );
    assert_eq!(number(&b, "max_abs_mv_delta"), 125.);
    assert_eq!(b.matches(r#""max_crossing_ps_delta":null"#).count(), 2);
    assert!(md.ends_with("| 125.0000 | 125.0000 | — |\n"));
}

#[test]
fn threshold_requires_a_baseline_a_timed_case_and_a_finite_nonnegative_percent() {
    let f = Fixture::new();
    for value in ["NaN", "inf", "-inf", "1e999", "-0.01"] {
        rejected(
            &f,
            f.imports().args(["--max-regression-pct", value]),
            "invalid --max-regression-pct",
        );
    }
    failure(
        f.imports().args(["--max-regression-pct", "0"]),
        "requires --baseline-json",
    );
    rejected(
        &f,
        f.imports().args(["--max-regression-pct", "0"]),
        "requires a timed case",
    );
    rejected(&f, f.imports().args(BASELINE), "duplicate --baseline-json");
    rejected(&f, &mut f.imports(), "reading baseline");
    failure(f.imports().arg("--baseline-json"), "missing value");
}

#[test]
fn malformed_ambiguous_failed_and_incomparable_baselines_cannot_publish() {
    let f = Fixture::new();
    let (extra, _) = success(
        f.imports()
            .args(BUDGET)
            .args(["--csv", "extra", "8", "gold"]),
    );
    f.write("previous.json", extra);
    rejected(
        &f,
        f.imports().args(BUDGET),
        "unexpected workload core case extra",
    );
    let (a, _) = success(f.imports().args(BUDGET));
    for (from, to, reason) in [
        ("zams.fair-bench/1", "zams.fair-bench/2", "schema"),
        (
            r#""schema":"#,
            r#""schema":null,"schema":"#,
            "duplicate JSON key",
        ),
        (
            r#""name":"device""#,
            r#""name":"ref""#,
            "duplicate workload",
        ),
        (
            r#""name":"device""#,
            r#""name":"old""#,
            "missing workload core case device",
        ),
        (
            r#""workload":"core""#,
            r#""deck":"core""#,
            "missing workload",
        ),
        (r#""threads":8"#, r#""threads":4"#, "thread count"),
        (
            r#""threshold_v":0.5"#,
            r#""threshold_v":1"#,
            "threshold mismatch",
        ),
        (
            r#""reference":"ref""#,
            r#""reference":"device""#,
            "reference case mismatch",
        ),
        (
            r#""accuracy_gate":"PASS""#,
            r#""accuracy_gate":"FAIL""#,
            "accuracy gate",
        ),
        (
            r#""max_abs_mv":125"#,
            r#""max_abs_mv":-1"#,
            "negative max_abs_mv",
        ),
        (r#""rms_mv":125"#, r#""rms_mv":1e999"#, "non-finite"),
        (
            r#""wall_ms":null"#,
            r#""wall_ms":{"median":1}"#,
            "timing for import",
        ),
        (
            r#""max_crossing_ps":0,"codes""#,
            r#""max_crossing_ps":null,"codes""#,
            "crossing availability",
        ),
    ] {
        assert!(a.contains(from), "{from}");
        f.write("previous.json", a.replace(from, to));
        rejected(&f, f.imports().args(BUDGET), reason);
    }
}

#[cfg(unix)]
mod timed {
    use super::*;

    fn run(f: &Fixture) -> Command {
        let mut cmd = f.cli();
        cmd.args(["--netlist", "deck.sp", "--runs", "1", "--reference", "A"])
            .args(["--command", "A", "1", "./run"])
            .args(["--command", "B", "4", "./run"]);
        cmd
    }

    // Set synthetic single-run timings well outside process-launch noise.
    fn timings(report: &str, a: u64, b: u64) -> String {
        let mut rest = report;
        let mut out = String::new();
        for ns in [a, b] {
            let (prefix, tail) = rest.split_once(r#""wall_ns":"#).unwrap();
            out.push_str(prefix);
            let ms = ns as f64 * 1e-6;
            out.push_str(&format!(
                r#""wall_ns":[{ns}],"wall_ms":{{"median":{ms},"q1":{ms},"q3":{ms},"iqr":0}},"#
            ));
            rest = &tail[tail.find(r#""paired_speedup""#).unwrap()..];
        }
        out + rest
    }

    #[test]
    fn every_timed_row_is_gated_and_report_only_mode_keeps_regressions() {
        let f = Fixture::new();
        f.program("run", r#"cat gold > "$2""#);
        let (a, _) = success(&mut run(&f));
        const SLOW: u64 = 1_000_000_000_000;
        const LIMIT: [&str; 2] = ["--max-regression-pct", "0"];
        f.write("previous.json", timings(&a, SLOW, SLOW));
        let (b, md) = success(run(&f).args(BASELINE).args(LIMIT));
        assert!(number(&b, "speedup_pct") > 0. && number(&b, "regression_pct") < 0.);
        assert!(md.contains("All timed rows passed the 0% regression limit."));
        f.write("previous.json", timings(&a, SLOW, 1));
        let (b, _) = success(run(&f).args(BASELINE));
        assert_eq!(number(&b, "baseline_median_ms"), 1e-6);
        let ms = number(&b, "current_median_ms");
        let regression = number(&b, "regression_pct");
        assert!(regression > 0.);
        assert_eq!(regression, ((ms * 1e6).round() - 1.) * 100.);
        rejected(
            &f,
            run(&f).args(LIMIT),
            "core FAIL: B: wall time regression",
        );
        f.write("previous.json", timings(&a, 1, SLOW));
        rejected(
            &f,
            run(&f).args(LIMIT),
            "core FAIL: A: wall time regression",
        );
    }

    #[test]
    fn mixed_reports_gate_timed_cases_and_keep_untimed_imports() {
        let f = Fixture::new();
        f.program("run", r#"cat gold > "$2""#);
        let mut cmd = run(&f);
        cmd.args(["--csv", "archive", "8", "gold"]);
        let (a, _) = success(&mut cmd);
        f.write(
            "previous.json",
            timings(&a, 1_000_000_000_000, 1_000_000_000_000),
        );
        let (b, md) = success(cmd.args(BASELINE).args(["--max-regression-pct", "0"]));
        assert_eq!(b.matches(r#""regression_pct":null"#).count(), 1);
        assert!(md.ends_with("| core | archive | — | — | — | — | 0 | 0 | 0 |\n"));
    }

    #[test]
    fn invalid_timing_is_rejected_before_launching_a_command() {
        let f = Fixture::new();
        f.program("run", r#"cat gold > "$2""#);
        let (a, _) = success(&mut run(&f));
        f.program("run", "touch launched");
        for (replacement, reason) in [
            ("0", "positive wall_ms"),
            ("-4", "positive wall_ms"),
            ("null", "number for median"),
            ("1e999", "non-finite"),
        ] {
            let invalid = timings(&a, 1_000_000, 1_000_000).replacen(
                r#""median":1"#,
                &format!(r#""median":{replacement}"#),
                1,
            );
            f.write("previous.json", invalid);
            rejected(&f, &mut run(&f), reason);
            assert!(!f.0.join("launched").exists());
        }
    }
}
