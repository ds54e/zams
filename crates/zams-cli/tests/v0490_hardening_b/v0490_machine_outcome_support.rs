//! Public result bytes, verdicts and file publication through the shipping CLI.
#![forbid(unsafe_code)]

use crate::{
    cold_cli::Bench,
    json::{parse, Json},
};
use std::fs;
use zams_cli::xwf2::Writer;

const DIVIDER: &str = "V1 in 0 2\nR1 in out 1k\nR2 out 0 1k\n.tran 1n 3n\n.dc V1 1 4 1";

fn result(b: &Bench, args: &[&str], code: i32, status: &str) -> String {
    let output = b.command(args).arg("--json").output().unwrap();
    assert_eq!(output.status.code(), Some(code), "{args:?} {output:?}");
    let text = String::from_utf8(output.stdout).unwrap();
    assert_eq!(text.matches('\n').count(), 1, "{text}");
    assert!(text.ends_with('\n'));
    let doc = parse(&text);
    assert_eq!(doc["schema"].string(), "zams.result/3");
    assert_eq!(doc["exit_code"].number(), f64::from(code));
    assert_eq!(doc["status"].string(), status);
    text
}

#[test]
fn waveform_labels_round_trip_and_only_nonfinite_cells_become_null() {
    let b = Bench::new();
    let controls: String = (1..=31).map(char::from).collect();
    let name = format!("電圧 \"\\NaN,inf,-inf🛰{controls}");
    let mut wave = Writer::new(
        fs::File::create(b.0.join("測定.zwf")).unwrap(),
        &["time_s".into(), name.clone(), "nul\0byte".into()],
    )
    .unwrap();
    for (i, sample) in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -0.0, 1.25]
        .into_iter()
        .enumerate()
    {
        wave.row(&[i as f64, sample, 1.]).unwrap();
    }
    wave.finish().unwrap();
    // NUL can occur in the recording but cannot be passed in argv.
    let summary = parse(&result(
        &b,
        &["wave", "summary", "測定.zwf"],
        0,
        "COMPLETED",
    ));
    assert!(summary["summary"]["signals"]
        .array()
        .iter()
        .any(|s| s["name"].string() == "nul\0byte"));
    let text = result(
        &b,
        &[
            "wave",
            "query",
            "測定.zwf",
            "--probe",
            &name,
            "-o",
            "結果.json",
        ],
        0,
        "COMPLETED",
    );
    assert_eq!(b.text("結果.json"), text);
    let doc = parse(&text);
    let table = &doc["runs"].array()[0]["table"];
    assert_eq!(table["columns"].array()[1]["name"].string(), name);
    let rows = table["rows"].array();
    assert_eq!(rows.len(), 5);
    for row in &rows[..3] {
        assert!(matches!(row.array()[1], Json::Null));
    }
    assert_eq!(rows[3].at(1).to_bits(), (-0.0_f64).to_bits());
    assert_eq!(rows[4].at(1), 1.25);
}

#[test]
fn verdicts_errors_and_overflowing_margins_match_the_process_exit() {
    let b = Bench::new();
    for (lower, code, status) in [("0", 0, "PASS"), ("1", 5, "INCONCLUSIVE"), ("3", 1, "FAIL")] {
        fs::write(
            b.0.join("spec.json"),
            format!(r#"{{"schema_version":1,"measurements":[{{"metric":"tdr","interval":[0,2],"mask":{{"lower":{lower}}}}}]}}"#),
        )
        .unwrap();
        let doc = parse(&result(&b, &["check", "si", "spec.json"], code, status));
        assert_eq!(doc["checks"].array()[0]["status"].string(), status);
    }
    fs::write(
        b.0.join("spec.json"),
        r#"{"schema_version":1,"measurements":[
            {"name":"a","metric":"tdr","interval":[0,2],"mask":{"lower":1}},
            {"name":"b","metric":"tdr","interval":[-1e308,-1e308],"mask":{"lower":1e308}}
        ]}"#,
    )
    .unwrap();
    let doc = parse(&result(&b, &["check", "si", "spec.json"], 1, "FAIL"));
    let checks = doc["checks"].array();
    assert_eq!(checks[0]["status"].string(), "INCONCLUSIVE");
    assert_eq!(checks[1]["status"].string(), "FAIL");
    assert!(matches!(checks[1]["margin"], Json::Null));

    b.deck("V1 a 0 1\nV2 a 0 2\n.op");
    for (args, code, diagnostic) in [
        (&["dc", "--unknown"][..], 2, "USAGE"),
        (&["op", "absent.sp"], 3, "INPUT"),
        (&["case.sp"], 4, "EXECUTION"),
        (&["dc", "case.sp", "-o", "missing/report.json"], 6, "OUTPUT"),
    ] {
        let doc = parse(&result(&b, args, code, "ERROR"));
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), diagnostic);
    }
}

#[test]
fn issue_1133_direct_orbit_verdicts_reach_stdout_and_saved_json() {
    let b = Bench::new();
    let check = |file: &str, code, status: &str, stability: &str, reason: &str| {
        let preview = result(&b, &[file, "-o", "orbit.json"], code, status);
        for doc in [parse(&preview), parse(&b.text("orbit.json"))] {
            assert_eq!(doc["exit_code"].number(), f64::from(code));
            assert_eq!(doc["status"].string(), status);
            assert_eq!(doc["summary"]["stability"].string(), stability);
            assert_eq!(doc["summary"]["reason_code"].string(), reason);
            let diagnostics = doc["diagnostics"].array();
            assert_eq!(diagnostics.len(), 1);
            assert_eq!(diagnostics[0]["code"].string(), reason);
            assert!(doc["runs"].array().is_empty());
        }
    };
    let drive = "V1 in 0 SIN(0 1 1meg)\nR1 in out 1k\n.save v(out)";
    // The affine charge has a stable orbit. A conditional with the same
    // sampled values cannot certify a constant derivative on both arms.
    let conditional = "C1 out 0 Q='if(x>0.8,2n*x,1n*x)'";
    for (analysis, card) in [("hb", ".hb 1meg 5"), ("pss", ".pss fund=1meg harms=5")] {
        b.deck(&format!("{drive}\nC1 out 0 Q='1n*x'\n{card}"));
        let preview = result(&b, &["case.sp", "-o", "orbit.json"], 0, "PASS");
        for doc in [parse(&preview), parse(&b.text("orbit.json"))] {
            assert_eq!(doc["exit_code"].number(), 0.);
            assert_eq!(doc["status"].string(), "PASS");
            assert_eq!(doc["summary"]["stability"].string(), "STABLE");
            assert!(doc["diagnostics"].array().is_empty());
            let runs = doc["runs"].array();
            assert_eq!(runs.len(), 1);
            assert_eq!(runs[0]["analysis"].string(), analysis);
        }
        b.deck(&format!("{drive}\n{conditional}\n{card}"));
        check(
            "case.sp",
            5,
            "INCONCLUSIVE",
            "UNKNOWN",
            "StabilityUndecidable",
        );
        fs::write(
            b.0.join("lc.scs"),
            format!(
                "simulator lang=spectre
I1 (0 out) isource type=sine ampl=1m freq=1M
C1 (out 0) capacitor c=1n
L1 (out 0) inductor l=1u
save out
carrier {analysis} fund=1M harms=5\n"
            ),
        )
        .unwrap();
        check(
            "lc.scs",
            5,
            "INCONCLUSIVE",
            "UNKNOWN",
            "StabilityUndecidable",
        );
    }
    b.deck(&format!(
        "{drive}\nC1 out 0 1n\nG1 out 0 out 0 -1.05m\n.hb 1meg 5"
    ));
    check("case.sp", 4, "ERROR", "UNSTABLE", "DRIVEN_ORBIT_UNSTABLE");

    // A later inconclusive solve must leave the preceding analysis intact.
    b.deck(&format!("{drive}\n{conditional}\n.op\n.hb 1meg 5"));
    let report = parse(&result(&b, &["case.sp"], 5, "INCONCLUSIVE"));
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 1);
    assert_eq!(runs[0]["analysis"].string(), "op");
    assert_eq!(runs[0]["table"]["rows"].array().len(), 1);
}

#[test]
fn seeded_trials_are_byte_identical_in_preview_and_full_report_across_workers() {
    let b = Bench::new();
    b.deck("V1 a 0 {agauss(1,0.2,1)}\nR1 a 0 1k\n.tran 1n 2n\n.assert v(a) max=1.1");
    let run = |threads| {
        let preview = result(
            &b,
            &[
                "mc",
                "case.sp",
                "--analysis",
                "tran",
                "--probe",
                "v(a)",
                "--seed",
                "34",
                "--runs",
                "32",
                "--threads",
                threads,
                "-o",
                "trials.json",
            ],
            1,
            "FAIL",
        );
        (preview, b.text("trials.json"))
    };
    let one = run("1");
    assert_eq!(one, run("4"));
    for (text, rows) in [(&one.0, 20), (&one.1, 32)] {
        let doc = parse(text);
        assert_eq!(doc["checks"].array().len(), 32);
        assert_eq!(doc["runs"].array()[0]["table"]["rows"].array().len(), rows);
    }
}

#[test]
fn dc_preserves_wire_format_and_changes_only_declared_worker_count() {
    let b = Bench::new();
    b.deck(DIVIDER);
    for workers in ["1", "4"] {
        let args = ["dc", "case.sp", "--probe", "v(out)", "--threads", workers];
        let version = zams_cli::json_envelope::PACKAGE_VERSION;
        let expected = format!(
            concat!(
                r#"{{"schema":"zams.result/3","zams_version":"{0}","git_sha":"{2}","verdict":"VACUOUS","#,
                r#""resolved_policy":{{"preset":"cx","customized":false,"solvpol2_sha256":null,"topology_digest":null,"artifact_digest":null,"pruned_floating_stubs":0,"permanent_shunt_siemens":0}},"#,
                r#""determinism":{{"thread_count":{1},"trajectory_hash":"cbf29ce484222325","fp_control_word_ok":true}},"rules_lock":null,"command":"dc","status":"COMPLETED","exit_code":0,"#,
                r#""provenance":{{"zams_version":"{}","threads":{}}},"summary":{{}},"#,
                r#""runs":[{{"analysis":"dc","index":0,"coordinates":{{}},"metrics":[],"#,
                r#""table":{{"columns":[{{"name":"source_value","unit":null}},{{"name":"v(out)","unit":"V"}}],"#,
                r#""rows":[[1,0.5],[2,1],[3,1.5],[4,2]],"total_rows":4,"truncated":false}}}}],"#,
                r#""total_rows":1,"truncated":false,"checks":[],"diagnostics":[],"artifacts":[]}}"#,
                "\n"
            ),
            version,
            workers,
            env!("BUILD_GIT_SHA")
        );
        assert_eq!(result(&b, &args, 0, "COMPLETED"), expected);
        assert_eq!(b.ok(&args), "source_value,v(out)\n1,0.5\n2,1\n3,1.5\n4,2\n");
    }
}

#[test]
fn reports_replace_the_directory_entry_and_preserve_old_readers_on_error() {
    let b = Bench::new();
    let report = b.0.join("結果.json");
    fs::write(&report, "previous").unwrap();
    fs::hard_link(&report, b.0.join("original")).unwrap();
    let text = result(&b, &["op", "missing.sp", "-o", "結果.json"], 3, "ERROR");
    assert_eq!(b.text("結果.json"), text);
    assert_eq!(b.text("original"), "previous");
    fs::create_dir(b.0.join("blocked.csv")).unwrap();
    result(
        &b,
        &["dc", "case.sp", "-o", "結果.json", "-o", "blocked.csv"],
        6,
        "ERROR",
    );
    assert_eq!(b.text("結果.json"), text);
}

#[test]
fn new_outputs_must_be_distinct_from_each_other_and_missing_inputs() {
    let b = Bench::new();
    b.deck(DIVIDER);
    for args in [
        &["dc", "case.sp", "--raw-out", "data.raw", "-o", "./data.raw"][..],
        &["dc", "--netlist", "absent.sp", "-o", "./absent.sp"],
        &["op", "absent.sp", "-o", "./absent.sp"],
        &[
            "wave",
            "query",
            "absent.zwf",
            "--probe",
            "v(a)",
            "-o",
            "absent.zwf",
        ],
    ] {
        result(&b, args, 2, "ERROR");
        assert!(!b.0.join("data.raw").exists());
        assert!(!b.0.join("absent.sp").exists());
        assert!(!b.0.join("absent.zwf").exists());
    }
    for path in ["file.json/", "file.json/."] {
        result(
            &b,
            &["dc", "case.sp", "--probe", "v(out)", "-o", path],
            6,
            "ERROR",
        );
        assert!(!b.0.join("file.json").exists());
    }
}

#[test]
fn expanded_corner_input_is_protected_from_the_combined_report() {
    let b = Bench::new();
    let src = format!("fixture\n{DIVIDER}\n.end\n");
    fs::write(b.0.join("TT.json"), &src).unwrap();
    result(
        &b,
        &[
            "study",
            "sim",
            "--corner",
            "TT={corner}.json",
            "--probe",
            "v(out)",
            "-o",
            "TT.json",
        ],
        2,
        "ERROR",
    );
    assert_eq!(b.text("TT.json"), src);
}

#[cfg(unix)]
#[test]
fn invalid_utf8_output_cannot_clobber_a_literal_replacement_character() {
    use std::{ffi::OsStr, os::unix::ffi::OsStrExt};
    let b = Bench::new();
    let name = "out\u{fffd}.json";
    fs::write(b.0.join(name), "previous").unwrap();
    let output = b
        .command(&["op", "missing.sp", "--json", "-o"])
        .arg(OsStr::from_bytes(b"out\xff.json"))
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(2));
    assert_eq!(
        parse(std::str::from_utf8(&output.stdout).unwrap())["exit_code"].number(),
        2.
    );
    assert_eq!(b.text(name), "previous");
    let text = result(&b, &["op", "missing.sp", "-o", name], 3, "ERROR");
    assert_eq!(b.text(name), text);
}

#[cfg(unix)]
#[test]
fn linked_ancestors_work_and_linked_leaves_are_never_touched() {
    use std::os::unix::fs::symlink;
    let b = Bench::new();
    b.deck(DIVIDER);
    symlink("cache", b.0.join("alias")).unwrap();
    result(
        &b,
        &[
            "dc",
            "case.sp",
            "--raw-out",
            "alias/same",
            "-o",
            "cache/same",
        ],
        2,
        "ERROR",
    );
    assert!(!b.0.join("cache/same").exists());
    let csv = "alias/波形\"\n\\\t\u{1f}.csv";
    let text = result(
        &b,
        &[
            "dc",
            "case.sp",
            "--probe",
            "v(out)",
            "-o",
            csv,
            "-o",
            "alias/結果.json",
        ],
        0,
        "COMPLETED",
    );
    assert_eq!(b.text("cache/結果.json"), text);
    let doc = parse(&text);
    let stored = doc["artifacts"].array()[0]["path"].string();
    assert_eq!(
        std::path::Path::new(stored),
        zams_api::clean_canonicalize(&b.0.join(csv)).unwrap()
    );
    assert!(b.text(csv).starts_with("source_value,v(out)\n"));
    result(
        &b,
        &["dc", "case.sp", "--raw-out", "alias/ok.raw"],
        0,
        "COMPLETED",
    );
    assert!(fs::read(b.0.join("cache/ok.raw"))
        .unwrap()
        .starts_with(b"Title:"));

    fs::write(b.0.join("cache/target"), "keep").unwrap();
    for target in ["target", "missing"] {
        for (command, flag, ext) in [
            ("dc", "--raw-out", "raw"),
            ("sim", "--raw-out", "raw"),
            ("op", "-o", "json"),
            ("dc", "-o", "csv"),
        ] {
            let file = format!("alias/{command}-{target}.{ext}");
            symlink(target, b.0.join(&file)).unwrap();
            let doc = parse(&result(&b, &[command, "case.sp", flag, &file], 6, "ERROR"));
            assert!(doc["artifacts"].array().is_empty());
            assert_eq!(
                fs::read_link(b.0.join(file)).unwrap().to_str(),
                Some(target)
            );
            assert_eq!(b.text("cache/target"), "keep");
            assert!(!b.0.join("cache/missing").exists());
        }
    }
}

#[cfg(unix)]
#[test]
fn backslash_deck_alias_is_protected_even_before_option_parsing() {
    let b = Bench::new();
    let original = format!("deck\n{DIVIDER}\n.end\n");
    fs::write(b.0.join("data/input.sp"), &original).unwrap();
    for extra in [&[][..], &["--json"]] {
        let args = ["dc", "--netlist", r"data\input.sp", "-o", "data/input.sp"];
        result(&b, &[&args[..], extra].concat(), 2, "ERROR");
        assert_eq!(b.text("data/input.sp"), original);
    }
}

#[cfg(unix)]
#[test]
fn diagnostic_words_in_paths_cannot_change_exits_or_claim_stability() {
    let b = Bench::new();
    b.deck(DIVIDER);
    for name in [
        "UNSUPPORTED_VAMS x",
        "UNDECIDABLE lambda=x",
        "unstable orbit in x",
    ] {
        std::os::unix::fs::symlink("missing", b.0.join(name)).unwrap();
        for (args, code, diagnostic) in [
            (&["op", name][..], 3, "INPUT"),
            (&["op", "case.sp", "-o", name], 6, "OUTPUT"),
            (&["sim", "case.sp", "--raw-out", name], 6, "OUTPUT"),
        ] {
            let doc = parse(&result(&b, args, code, "ERROR"));
            assert_eq!(doc["diagnostics"].array()[0]["code"].string(), diagnostic);
            assert!(matches!(&doc["summary"], Json::Object(o) if !o.contains_key("stability")));
        }
        assert!(b.0.join(name).is_symlink());
    }
}
