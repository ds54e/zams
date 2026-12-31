//! Exercise the public protocol at the process boundary, including failed runs.
#![forbid(unsafe_code)]
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[cfg(unix)]
#[allow(dead_code)]
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/test_dir.rs"]
mod test_dir;

use json::{parse, Json};
use std::{fs, path::PathBuf, process::Command};

struct Case(PathBuf);
impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
impl Case {
    fn new() -> Self {
        let b = Self(test_dir::create("v022"));
        b.write(
            "ok.sp",
            "* divider\nV1 a 0 1\nR1 a 0 1k\n.tran 1n 35n\n.end",
        );
        b
    }
    fn write(&self, file: &str, text: &str) {
        fs::write(self.0.join(file), text).unwrap()
    }
    fn read(&self, file: &str) -> String {
        fs::read_to_string(self.0.join(file)).unwrap()
    }
    fn run(&self, args: &[&str], exit: i32) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(
            out.status.code(),
            Some(exit),
            "{args:?} {}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    }
    fn doc(&self, args: &[&str], exit: i32) -> Json {
        let out = self.run(&[args, &["--json"]].concat(), exit);
        let j = parse(&out);
        assert_eq!(j["schema"].string(), "zams.result/3");
        assert_eq!(j["exit_code"].number(), f64::from(exit));
        assert!(
            matches!(j["summary"], Json::Object(_)) && matches!(j["provenance"], Json::Object(_))
        );
        for key in ["artifacts", "checks", "runs", "diagnostics"] {
            j[key].array();
        }
        for diag in j["diagnostics"].array() {
            for field in [
                "code", "severity", "file", "line", "object", "t_s", "message", "hint",
            ] {
                let _ = &diag[field];
            }
        }
        j
    }
}
#[test]
fn json_is_one_document_on_every_exit() {
    let b = Case::new();
    b.write("bad.sp", "* conflict\nV1 a 0 1\nV2 a 0 2\n.op\n.end");
    b.write(
        "late.sp",
        &b.read("ok.sp")
            .replace(".end", ".meas tran lost when v(a)=4\n.end"),
    );
    b.write(
        "fail.sp",
        &b.read("late.sp")
            .replace(".end", ".assert v(a) max=0.5\n.end"),
    );
    for (name, code) in [
        ("ok.sp", 0),
        ("fail.sp", 1),
        ("unknown", 2),
        ("absent.sp", 3),
        ("bad.sp", 4),
        ("late.sp", 5),
    ] {
        b.doc(&[name], code);
    }
    b.doc(&["sim", "--netlist", ""], 2);
    let path = b.0.join("install");
    let archive = [
        "pdk",
        "install",
        "--from-archive",
        "absent.tar.gz",
        "--dest",
        path.to_str().unwrap(),
        "--sha256",
    ];
    b.doc(&[&archive[..], &["bad"]].concat(), 2);
    let input = b.doc(&[&archive[..], &[&"0".repeat(64)]].concat(), 3);
    assert_eq!(input["diagnostics"].array()[0]["code"].string(), "INPUT");
    b.doc(&["ok.sp", "-o", "absent/path.csv"], 6);
    for (file, code) in [("fail.sp", 1), ("late.sp", 5)] {
        let doc = b.doc(
            &[
                "sim", file, "--probe", "v(a)", "-o", "a.raw", "-o", "a.zwf", "-o", "a.csv",
            ],
            code,
        );
        assert_eq!(doc["artifacts"].array().len(), 3);
        assert!(b.read("a.csv").lines().count() > 21);
    }
}
#[cfg(unix)]
#[test]
fn chatty_osdi_cannot_corrupt_stdout() {
    let b = Case::new();
    b.write(
        "chat.c",
        r#"#include <stdio.h>
#include "mock_compat.c"
__attribute__((constructor)) static void greet(void) {puts("native output");fflush(stdout);}
"#,
    );
    native::compile(
        &b.0.join("chat.c"),
        &b.0.join("chat.osdi"),
        &[
            "-DSTRIDE=400",
            "-DCONTRACT",
            "-DCONTRACT_DELAY",
            "-DAC_DELAY",
        ],
    );
    b.doc(
        &["sim", "ok.sp", "--osdi", "chat.osdi", "--probe", "v(a)"],
        0,
    );
}
#[test]
fn late_output_failure_is_six_and_rolls_back() {
    let b = Case::new();
    fs::create_dir(b.0.join("dir.csv")).unwrap();
    let j = b.doc(
        &[
            "ok.sp", "-o", "a.raw", "-o", "dir.csv", "-o", "a.zwf", "-o", "out.json",
        ],
        6,
    );
    assert!(j["artifacts"].array().is_empty());
    for path in ["a.raw", "a.zwf", "out.json"] {
        assert!(!b.0.join(path).exists())
    }
    b.doc(&["ok.sp", "-o", "a.raw", "-o", "a.raw"], 2);
    b.doc(&["ok.sp", "-o", "-"], 2);
}
#[test]
fn solve_failure_keeps_finished_waves() {
    let b = Case::new();
    b.write(
        "partial.sp",
        "* conflict\nV1 a 0 1\nR1 a 0 1k\n.op\n.tran 1n 3n\n.alter bad\nV2 a 0 2\n.end",
    );
    let j = b.doc(&["partial.sp", "-o", "partial.raw"], 4);
    assert!(matches!(j["artifacts"].array()[0]["complete"], Json::False));
    assert!(fs::read(b.0.join("partial.raw"))
        .unwrap()
        .starts_with(b"Title:"));
}
#[test]
fn check_sees_row_21() {
    let b = Case::new();
    let csv = b.run(&["sim", "ok.sp", "--probe", "v(a)"], 0);
    assert!(csv.lines().count() > 21);
    b.write(
        "gold.csv",
        &format!("{},0\n", csv.rsplit_once(',').unwrap().0),
    );
    b.doc(
        &[
            "check",
            "--netlist",
            "ok.sp",
            "--probe",
            "v(a)",
            "--golden-csv",
            "gold.csv",
        ],
        1,
    );
}
#[test]
fn threads_zero_ulp_json() {
    let b = Case::new();
    b.write(
        "grid.sp",
        "* grid\nV1 a 0 1\nR1 a 0 1k\n.dc V1 0 9999 1\n.end",
    );
    let mut baseline = None;
    for n in ["1", "4", "8", "12", "20"] {
        let out = b.run(&["grid.sp", "--threads", n, "--json", "-o", "full.json"], 0);
        let j = parse(&out);
        let table = &j["runs"].array()[0]["table"];
        assert_eq!(table["total_rows"].number(), 10000.);
        assert!(matches!(table["truncated"], Json::True));
        assert_eq!(table["rows"].array().len(), 20);
        assert_eq!(
            parse(&b.read("full.json"))["runs"].array()[0]["table"]["rows"]
                .array()
                .len(),
            10000
        );
        let comparable = crate::result::serial_provenance(&out);
        assert_eq!(&comparable, baseline.get_or_insert(comparable.clone()));
    }
}
#[test]
fn retired_names_refuse_grouped_forms_work() {
    let b = Case::new();
    for cmd in [
        "pvt",
        "tf",
        "xf",
        "pz",
        "gm-id",
        "dcmatch",
        "hbmatch",
        "tranmatch",
        "acmatch",
        "stbmatch",
        "pac",
        "pnoise",
        "soa",
        "zoom",
        "compile",
        "check-bin",
        "rc",
        "four",
        "fft",
        "wave slice",
        "tran",
    ] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .args(cmd.split_whitespace())
            .arg("--json")
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(2));
        let text = std::str::from_utf8(&out.stdout).unwrap();
        assert_eq!(text.lines().count(), 1);
        let doc = parse(text);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(doc["status"].string(), "ERROR");
        assert_eq!(doc["verdict"].string(), "INCOMPLETE");
        assert_eq!(doc["exit_code"].number(), 2.);
        let hint = format!("{cmd} replaced_by ");
        assert!(doc["diagnostics"].array()[0]["message"]
            .string()
            .contains(&hint));
        assert!(String::from_utf8_lossy(&out.stderr).contains(&hint));
    }
    for cmd in [
        "study",
        "study sim",
        "dc --tf",
        "pss --pac",
        "pss --pnoise",
        "mismatch dc",
        "hb",
        "sp",
        "sim",
    ] {
        assert!(b
            .run(
                &format!("{cmd} --help")
                    .split_whitespace()
                    .collect::<Vec<_>>(),
                0
            )
            .contains("Usage:"));
    }
    b.doc(&["sp", "--tdr"], 2);
}

#[test]
fn hb_unstable_is_four() {
    let b = Case::new();
    for (load, exit) in [
        ("G1 out 0 out 0 -0.003\nC1 out 0 1n", 4),
        ("C1 out 0 1meg", 5),
    ] {
        b.write(
            "hb.sp",
            &format!("* driven\nV1 in 0 sin(0 1 1meg)\nR1 in out 1k\n{load}\n.end"),
        );
        for n in ["9", "17"] {
            let j = b.doc(
                &[
                    "hb",
                    "hb.sp",
                    "--fund",
                    "1meg",
                    "--harmonics",
                    n,
                    "--probe",
                    "v(out)",
                    "--spectrum",
                ],
                exit,
            );
            if exit == 5 {
                assert_eq!(j["summary"]["stability"].string(), "UNKNOWN");
                assert!(!j["runs"].array().is_empty());
            }
        }
    }
}

const SV: &str = "`timescale 1ps/1fs\nmodule dut(input data, clk); endmodule";
const COSIM: &[&str] = &[
    "cosim",
    "edges.sp",
    "dut.sv",
    "--connect",
    "map.json",
    "--top",
    "dut",
];
fn timing(v2: bool, limits: &str) -> Case {
    let b = Case::new();
    b.write(
        "edges.sp",
        "Timing
Vdd vdd 0 1
Vd d 0 PWL(0 0 10p 0 22p 1 30p 1 40p 0 50p 0 62p 1 70p 1 80p 0 90p 0 102p 1)
Vc c 0 PWL(0 0 12p 0 20p 1)
.tran 1p 120p
.end",
    );
    b.write("dut.sv", SV);
    let version = if v2 { r#""auto_connect":false,"# } else { "" };
    b.write("map.json",&format!(r#"{{"schema_version":3,"structure":{{{version}"settings":{{"low_ratio":0.25,"high_ratio":0.5}},"ports":{{"a2d":[{{"port":"data","node":"d"}},{{"port":"clk","node":"c"}}]}}}},"checks":{{"setup_hold":[{{"name":"io","data":"data","clock":"clk"{limits}}}]}}}}"#));
    b
}
#[test]
fn cosim_limits_bind() {
    for v2 in [false, true] {
        for (limits, exit, count) in [
            ("", 0, 0),
            (r#","setup_ps":0"#, 0, 2),
            (r#","hold_ps":1"#, 1, 2),
            (r#","clock_edge":"falling","setup_ps":1"#, 5, 2),
            (r#","hold_ps":1,"report_only":true"#, 0, 2),
        ] {
            let b = timing(v2, limits);
            for mode in [&[][..], &["--no-wave"], &["--incremental"], &["--sweep"]] {
                let j = b.doc(&[COSIM, mode].concat(), exit);
                assert_eq!(j["command"].string(), "cosim");
                assert_eq!(j["checks"].array().len(), count);
                if limits.contains("report_only") {
                    for check in j["checks"].array() {
                        assert!(matches!(check["binding"], Json::False));
                        assert_eq!(check["status"].string(), "FAIL");
                    }
                }
            }
        }
    }
}
#[test]
fn presentation_flags_keep_cache_key() {
    let b = timing(false, r#","hold_ps":1"#);
    b.run(&[COSIM, &["--incremental"]].concat(), 1);
    let j = b.doc(&[COSIM, &["--incremental", "-o", "hit.zwf"]].concat(), 1);
    assert!(matches!(j["summary"]["cache_hit"], Json::True));
}
#[test]
fn short_pulse_keeps_all_waves() {
    let b = timing(false, "");
    let j = b.doc(
        &[
            COSIM,
            &[
                "--min-pulse-ps",
                "40",
                "-o",
                "x.zwf",
                "-o",
                "x.events",
                "-o",
                "x.fst",
                "-o",
                "x.vcd",
            ],
        ]
        .concat(),
        1,
    );
    assert_eq!(j["summary"]["pulse_violations"].number(), 4.);
    assert!(b.read("x.events").contains("96.000"));
    assert!(b.read("x.vcd").contains("#120000"));
    for path in ["x.fst", "x.zwf"] {
        assert!(b.0.join(path).metadata().unwrap().len() > 100);
    }
    b.doc(&["wave", "summary", "x.zwf"], 0);
}
#[test]
fn peer_death_flushes_prefix() {
    let b = timing(false, "");
    b.write(
        "dut.sv",
        &SV.replace("endmodule", "initial #55 $finish; endmodule"),
    );
    let j = b.doc(
        &[COSIM, &["-o", "prefix.zwf", "-o", "prefix.events"]].concat(),
        4,
    );
    assert!(matches!(j["artifacts"].array()[0]["complete"], Json::False));
    assert!(b.doc(&["wave", "summary", "prefix.zwf"], 0)["summary"]["points"].number() > 1.);
    assert!(b.read("prefix.events").contains("37."));
}

#[test]
fn every_public_parser_reports_usage_as_json() {
    let b = Case::new();
    let help = b.run(&["--help"], 0);
    let mut count = 0;
    for command in help
        .lines()
        .filter_map(|line| line.strip_prefix("  "))
        .filter_map(|line| line.split_whitespace().next())
        .filter(|s| s.starts_with(|c: char| c.is_ascii_lowercase()))
    {
        let doc = b.doc(&[command, "--no-such-option"], 2);
        assert_eq!(doc["command"].string(), command);
        assert!(!doc["diagnostics"].array().is_empty());
        count += 1;
    }
    assert_eq!(count, 33);
}

#[cfg(unix)]
#[test]
fn closed_result_pipe_is_a_quiet_output_failure() {
    let b = Case::new();
    b.write(
        "grid.sp",
        "* grid\nV1 a 0 1\nR1 a 0 1k\n.dc V1 0 9999 1\n.end",
    );
    // Close the reader before spawn so the child cannot win the race to write.
    let (reader, writer) = std::io::pipe().unwrap();
    drop(reader);
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .args(["grid.sp", "--json"])
        .stdout(writer)
        .output()
        .unwrap();
    assert_eq!(result.status.code(), Some(6));
    assert!(result.stderr.is_empty());
}

#[test]
fn explicit_csv_keeps_analysis_tables_for_files_and_json() {
    let b = Case::new();
    b.write(
        "divider.sp",
        "divider
V1 in 0 DC 1 AC 1
R1 in out 1k
R2 out 0 1k
.dc V1 0 1 1
.ac lin 2 1meg 10meg
.noise v(out) V1 lin 2 1meg 10meg
.sens v(out)
.end",
    );
    for args in [
        &["ac", "divider.sp", "--probe", "v(out)"][..],
        &["noise", "divider.sp"],
        &["sens", "divider.sp"],
        &["mc", "divider.sp", "--probe", "v(out)", "--runs", "2"],
        &["op", "divider.sp"],
        &["dc", "divider.sp", "--probe", "v(out)"],
    ] {
        let csv = [args, &["--format", "csv"]].concat();
        assert_eq!(b.run(&csv, 0), b.run(args, 0));
        b.run(&[args, &["--out", "default.csv"]].concat(), 0);
        b.run(&[&csv[..], &["--out", "explicit.csv"]].concat(), 0);
        assert_eq!(b.read("explicit.csv"), b.read("default.csv"));

        let expected = b.run(&[args, &["--json"]].concat(), 0);
        assert_eq!(b.run(&[&csv[..], &["--json"]].concat(), 0), expected);
        b.run(&[&csv[..], &["--out", "table.json"]].concat(), 0);
        let doc = parse(&b.read("table.json"));
        let rows = doc["runs"].array()[0]["table"]["rows"].array();
        assert_eq!(rows.len() + 1, b.read("default.csv").lines().count());
    }
}

#[test]
fn input_diagnostics_locate_deck_cards_including_nested_files() {
    let b = Case::new();
    let part = if cfg!(windows) {
        "bad part.inc"
    } else {
        "bad: part:2: test.inc"
    };
    b.write(part, "* broken device\nD1 a b unknown\n");
    b.write("inc.sp", &format!("* root\n.include \"{part}\"\n.op\n.end"));
    b.write("bad.sp", "* t\nV1 in 0 1\nR1 in\n.op\n.end");
    b.write("missing.sp", "* t\n.include missing.inc\n.end");
    b.write(
        "bad.scs",
        "simulator lang=spectre\nr (a 0) resistor r=missing\nop1 dc",
    );
    for (args, file, line) in [
        (&["bad.sp"][..], "bad.sp", 3),
        (&["check", "--netlist", "bad.sp"], "bad.sp", 3),
        (&["op", "inc.sp"], part, 2),
        (&["inc.sp"], part, 2),
        (&["op", "missing.sp"], "missing.sp", 2),
        (&["bad.scs"], "bad.scs", 2),
    ] {
        let doc = b.doc(args, 3);
        let d = &doc["diagnostics"].array()[0];
        let path = zams_api::clean_canonicalize(&b.0.join(file)).unwrap();
        assert_eq!(d["file"].string(), path.to_str().unwrap());
        assert_eq!(d["line"].number(), f64::from(line));
        assert!(d["message"]
            .string()
            .contains(&format!("{}:{line}:", path.display())));
    }
    let doc = b.doc(&["op", "absent.sp"], 3);
    let d = &doc["diagnostics"].array()[0];
    assert!(matches!(d["file"], Json::Null) && matches!(d["line"], Json::Null));
}

#[test]
fn csv_and_json_files_preserve_all_rows_and_exclude_the_report_hash() {
    let b = Case::new();
    b.write(
        "curve.sp",
        "* curve\nV1 a 0 1\nR1 a 0 1k\n.dc V1 0 40 1\n.end",
    );
    let doc = b.doc(
        &[
            "dc", "curve.sp", "--probe", "v(a)", "-o", "all.csv", "--out", "all.json",
        ],
        0,
    );
    assert_eq!(doc["runs"].array()[0]["table"]["rows"].array().len(), 20);
    assert_eq!(b.read("all.csv").lines().count(), 42);
    let file = parse(&b.read("all.json"));
    assert_eq!(file["runs"].array()[0]["table"]["rows"].array().len(), 41);
    for report in [&doc, &file] {
        let [artifact] = report["artifacts"].array() else {
            panic!("expected exactly one artifact")
        };
        assert_eq!(artifact["format"].string(), "csv");
        assert_eq!(
            artifact["sha256"].string(),
            zams_osdi::OsdiLibrary::file_sha256(&b.0.join("all.csv")).unwrap()
        );
    }
}

#[test]
fn trial_assertions_survive_resume_and_thread_changes() {
    let b = Case::new();
    b.write("trials.sp", "* sampled bias\nV1 a 0 {agauss(1,0.2,1)}\nR1 a 0 1k\n.tran 1n 2n\n.assert v(a) max=1.3\n.end");
    let trials = [
        "mc",
        "--netlist",
        "trials.sp",
        "--analysis",
        "tran",
        "--probe",
        "v(a)",
        "--runs",
        "512",
        "--seed",
        "34",
        "--json",
    ];
    let mut baseline = None;
    for threads in ["1", "4", "12", "12"] {
        let bytes = b.run(&[&trials[..], &["--threads", threads]].concat(), 1);
        let doc = parse(&bytes);
        let checks = doc["checks"].array();
        assert_eq!(checks.len(), 512);
        for (i, c) in checks.iter().enumerate() {
            assert_eq!(c["point"].number(), i as f64);
            assert_eq!(c["status"].string() == "FAIL", c["value"].number() > 1.3);
        }
        assert_eq!(&bytes, baseline.get_or_insert(bytes.clone()));
    }
    let campaign = [
        &["study"][..],
        &trials,
        &["--campaign", "campaign", "--threads", "12"],
    ]
    .concat();
    let cold = parse(&b.run(&campaign, 1));
    let warm = parse(&b.run(&[&campaign[..], &["--resume"]].concat(), 1));
    for doc in [&cold, &warm] {
        assert_eq!(doc["status"].string(), "FAIL");
        let overall = &doc["summary"]["overall"];
        let failed = overall["assertion_failures"].number();
        assert!(failed > 0. && failed < 512.);
        assert_eq!(overall["yield"].number(), 1. - failed / 512.);
        assert_eq!(overall["solver_failures"].number(), 0.);
    }
    assert_eq!(
        cold["summary"]["overall"]["yield"].number(),
        warm["summary"]["overall"]["yield"].number()
    );
}

#[test]
fn direct_failure_reports_replace_stale_files_and_keep_solved_points() {
    let b = Case::new();
    b.write(
        "bad.sp",
        "* conflict\nV1 a 0 1\nR1 a 0 1k\n.op\n.alter bad\nV2 a 0 2\n.end",
    );
    for cmd in ["op", "dc"] {
        for (file, code) in [("--bad-option", 2), ("absent.sp", 3), ("bad.sp", 4)] {
            b.write("failure.json", "stale");
            b.run(
                &[
                    cmd,
                    file,
                    "-o",
                    "failure.json",
                    "-o",
                    "partial.csv",
                    "-o",
                    "partial.raw",
                ],
                code,
            );
            let j = parse(&b.read("failure.json"));
            assert_eq!(j["schema"].string(), "zams.result/3");
            assert_eq!(j["exit_code"].number(), f64::from(code));
            if code == 4 {
                assert_eq!(j["runs"].array()[0]["table"]["rows"].array().len(), 1);
                assert_eq!(j["artifacts"].array().len(), 2);
                for artifact in j["artifacts"].array() {
                    assert!(matches!(artifact["complete"], Json::False));
                }
                assert!(fs::read(b.0.join("partial.raw"))
                    .unwrap()
                    .starts_with(b"Title:"));
                assert_eq!(b.read("partial.csv").lines().count(), 2);
            }
        }
    }
}

impl Case {
    // Compare the entire CSV and both JSON views, including signed zeros and
    // the artifact hash. Only solver worker provenance can differ.
    fn table_outputs(&self, args: &[&str], code: i32) -> (String, String, Json) {
        let run = |threads: &str| {
            let invoke = |extra: &[&str]| {
                let output = Command::new(env!("CARGO_BIN_EXE_zams"))
                    .current_dir(&self.0)
                    .env("RAYON_NUM_THREADS", threads)
                    .args(args)
                    .args(["--threads", threads])
                    .args(extra)
                    .output()
                    .unwrap();
                assert_eq!(output.status.code(), Some(code), "{args:?} {output:?}");
                String::from_utf8(output.stdout).unwrap()
            };
            let plain = invoke(&[]);
            let preview = invoke(&["--json", "-o", "out.csv", "-o", "out.json"]);
            let full = self.read("out.json");
            fs::remove_file(self.0.join("out.json")).unwrap();
            for text in [&preview, &full] {
                assert_eq!(parse(text)["exit_code"].number(), f64::from(code));
            }
            let csv = self.0.join("out.csv");
            let file = if csv.exists() {
                let text = self.read("out.csv");
                fs::remove_file(csv).unwrap();
                text
            } else {
                String::new()
            };
            let normalize = |text: String| crate::result::serial_provenance(&text);
            (plain, file, normalize(preview), normalize(full))
        };
        let one = run("1");
        assert_eq!(one, run("4"), "{args:?}");
        (one.0, one.1, parse(&one.3))
    }
}

#[test]
fn issue_1948_failed_mc_replaces_stale_csv_and_keeps_all_trials() {
    let b = Case::new();
    b.write(
        "mc.sp",
        "one bad draw
.param x=agauss(1,0.5,1)
V1 a 0 1
R1 a b {1k*sqrt(x)}
R2 b 0 1k
.end",
    );
    b.write("out.csv", "stale");
    let (stdout, csv, doc) = b.table_outputs(
        &[
            "mc",
            "--netlist",
            "mc.sp",
            "--analysis",
            "dc",
            "--probe",
            "v(b)",
            "--seed",
            "0",
            "--runs",
            "40",
        ],
        4,
    );
    assert_eq!(csv, stdout);
    assert_eq!(csv.lines().count(), 41);
    assert_eq!(csv.lines().nth(18), Some("17,failed,"));
    let rows = doc["runs"].array()[0]["table"]["rows"].array();
    assert_eq!(rows.len(), 40);
    assert_eq!(rows[17].array()[1].string(), "failed");
    assert!(matches!(rows[17].array()[2], Json::Null));
}

#[test]
fn issue_1955_failed_analysis_sweeps_keep_only_whole_points_in_order() {
    let b = Case::new();
    let deck = "* log domain failure at point 2
.param lim=1
V1 in 0 DC 1 AC 1
R1 in out 1k
C1 out 0 10p
R3 out 0 {lim*1k}
B1 x 0 V={ln(lim-v(in))}
R2 x 0 1k
.step param lim list 3 2 0.5 4
.ac lin 2 1meg 2meg
.end";
    b.write(
        "ac.sp",
        &deck.replace(".end", ".meas ac pk max vm(out)\n.end"),
    );
    b.write("op.sp", &deck.replace(".ac lin 2 1meg 2meg", ".op"));
    b.write("noise.sp", &deck.replace(".ac ", ".noise v(out) V1 "));
    b.write(
        "sp.sp",
        &deck
            .replace("V1 in 0 DC 1 AC 1", "P1 in 0 port=1 z0=50 dc=1")
            .replace(".ac ", ".sp "),
    );
    for (args, code, count) in [
        (&["ac", "ac.sp", "--probe", "v(out)"][..], 3, 2),
        (&["ac", "--xf", "ac.sp", "--probe", "v(out)"], 3, 2),
        (&["sens", "ac.sp", "--probe", "v(out)"], 3, 5),
        (&["op", "op.sp"], 3, 1),
        (&["noise", "noise.sp"], 3, 2),
        (&["sp", "--netlist", "sp.sp"], 4, 2),
    ] {
        let (stdout, csv, doc) = b.table_outputs(args, code);
        let runs = doc["runs"].array();
        assert_eq!(runs.len(), 2, "{args:?}");
        for (i, run) in runs.iter().enumerate() {
            let lim = 3. - i as f64;
            assert_eq!(run["coordinates"]["lim"].number(), lim);
            let rows = run["table"]["rows"].array();
            assert_eq!(rows.len(), count);
            assert!(rows.iter().all(|row| row.at(0) == lim));
            if args[0] == "ac" && !args.contains(&"--xf") {
                assert_eq!(run["measurements"]["pk"].number(), rows[0].at(4));
            }
        }
        for table in [stdout, csv] {
            let mut lines = table.lines();
            assert!(lines.next().unwrap().starts_with("lim,"));
            for value in ["3,", "2,"] {
                for _ in 0..count {
                    assert!(lines.next().unwrap().starts_with(value));
                }
            }
            assert!(lines.next().is_none());
        }
        assert!(matches!(
            doc["artifacts"].array()[0]["complete"],
            Json::False
        ));
        assert!(doc["diagnostics"].array()[0]["message"]
            .string()
            .contains(r#"sweep 2 {"lim":5e-1}"#));
    }
    b.write("ac.sp", &deck.replace("3 2 0.5 4", "0.5 3"));
    let (stdout, csv, doc) = b.table_outputs(&["ac", "ac.sp", "--probe", "v(out)"], 3);
    assert!(stdout.is_empty() && csv.is_empty() && doc["runs"].array().is_empty());
    assert!(doc["diagnostics"].array()[0]["message"]
        .string()
        .contains(r#"sweep 0 {"lim":5e-1}"#));
}

#[test]
fn issue_1956_undecided_hb_has_no_csv_table() {
    let b = Case::new();
    b.write(
        "u.sp",
        "* dynamic wave feedback
V1 in 0 SIN(0.5 0.2 100meg)
R0 in a 50
T1 a 0 c 0 z0=50 td=1n
C1 c 0 1p
T2 c 0 b 0 z0=80 td=0.7n
RL b 0 200
D1 b 0 dd
.model dd d is=1e-14
.end",
    );
    let (_, csv, doc) = b.table_outputs(
        &[
            "hb",
            "--netlist",
            "u.sp",
            "--probe",
            "v(b)",
            "--fund",
            "100meg",
            "--harmonics",
            "9",
        ],
        5,
    );
    assert!(csv.is_empty() && doc["artifacts"].array().is_empty());
    assert_eq!(doc["summary"]["stability"].string(), "UNKNOWN");
    let diagnostics = doc["diagnostics"].array();
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(diagnostics[0]["code"].string(), "StabilityUndecidable");
}

#[test]
fn issue_1957_nonfinite_numbers_keep_their_csv_spelling_and_json_nulls() {
    let b = Case::new();
    b.write(
        "tf.sp",
        "* open input
V1 in 0 1
E1 o 0 in 0 2
R1 o out 1k
R2 out 0 1k
.tf v(out) V1
.op
.end",
    );
    let (stdout, csv, doc) = b.table_outputs(&["dc", "--tf", "--netlist", "tf.sp"], 0);
    assert_eq!(stdout, "gain,rin,rout\n1,inf,500\n");
    assert_eq!(csv, stdout);
    assert!(matches!(
        doc["runs"].array()[0]["table"]["rows"].array()[0].array()[1],
        Json::Null
    ));

    b.write(
        "ports.sp",
        "* isolated ports with passive and active terminations
P1 a 0 port=1 z0=50
P2 b 0 port=2 z0=50
R1 a 0 100
R2 b 0 {rr}
.step param rr list 100 -100
.sp lin 1 1meg 1meg 1
.end",
    );
    let (stdout, csv, doc) = b.table_outputs(&["sp", "--netlist", "ports.sp"], 0);
    assert_eq!(csv, stdout);
    assert!(csv.contains(",NaN,NaN,NaN,NaN,NaN,inf,"));
    assert!(csv.contains(",NaN,NaN,NaN,NaN,NaN,-inf,"));
    for row in doc["runs"].array()[0]["table"]["rows"].array() {
        assert!(row.array()[10..16].iter().all(|v| matches!(v, Json::Null)));
    }
}

#[test]
fn issue_1250_failed_sim_sweep_keeps_completed_measurements_and_names_the_failed_point() {
    let b = Case::new();
    b.write(
        "sweep.sp",
        "* log domain failure at the last point
.param lim=1
V1 in 0 PWL(0 0 10u 1)
R1 in out 1k
C1 out 0 10p
B1 x 0 V={ln(lim-v(in))}
R2 x 0 1k
.step param lim list 3 2 0.5
.tran 1u 10u
.meas tran pk max v(out)
.end",
    );
    let sim = ["sim", "sweep.sp", "--probe", "v(out)"];
    let stdout = b.doc(&[&sim[..], &["-o", "out.json"]].concat(), 4);
    b.run(&[&sim[..], &["--out", "alias.json"]].concat(), 4);
    let csv = b.run(&sim, 4);
    assert!(csv.starts_with("lim,time_s,v(out)"));
    for doc in [
        stdout,
        parse(&b.read("out.json")),
        parse(&b.read("alias.json")),
    ] {
        assert_eq!(doc["status"].string(), "ERROR");
        assert_eq!(doc["exit_code"].number(), 4.);
        assert_eq!(doc["total_rows"].number(), 2.);
        assert_eq!(doc["runs"].array().len(), 2);
        for (i, run) in doc["runs"].array().iter().enumerate() {
            assert_eq!(run["index"].number(), i as f64);
            assert_eq!(run["coordinates"]["lim"].number(), 3. - i as f64);
            let peak = &run["metrics"].array()[0];
            assert_eq!(peak["name"].string(), "pk");
            assert!((peak["value"].number() - 0.999).abs() < 1e-5);
        }
        let error = &doc["diagnostics"].array()[0];
        assert_eq!(error["code"].string(), "EXECUTION");
        assert!(error["message"]
            .string()
            .contains(r#"sweep 2 {"lim":5e-1}"#));
    }
}

#[test]
fn issue_1251_inconclusive_sweep_preview_shows_the_missing_crossing() {
    let b = Case::new();
    b.write(
        "cross.sp",
        "* only the last point misses the crossing
.param r=1k
V1 a 0 PWL(0 0 1u 1)
R1 a b {r}
R2 b 0 1k
C1 b 0 1p
.tran 100n 1u
.meas tran tx when v(b)=0.2503
.step param r 100 3000 100
.end",
    );
    for cmd in [&["cross.sp"][..], &["sim", "cross.sp", "--probe", "v(b)"]] {
        let preview = b.doc(&[cmd, &["-o", "all.json"]].concat(), 5);
        assert_eq!(preview["status"].string(), "INCONCLUSIVE");
        assert_eq!(preview["total_rows"].number(), 30.);
        assert_eq!(preview["runs"].array().len(), 20);
        assert!(matches!(preview["truncated"], Json::True));
        let run = &preview["runs"].array()[0];
        assert_eq!(run["index"].number(), 29.);
        assert_eq!(run["coordinates"]["r"].number(), 3000.);
        assert_eq!(run["metrics"].array()[0]["name"].string(), "tx");
        assert!(matches!(run["metrics"].array()[0]["value"], Json::Null));
        let message = preview["diagnostics"].array()[0]["message"].string();
        assert!(
            message.contains("tx") && message.contains(r#"run 29 {"r":3000}"#),
            "{message}"
        );
        let full = parse(&b.read("all.json"));
        assert_eq!(full["runs"].array().len(), 30);
        for (i, point) in full["runs"].array().iter().enumerate() {
            assert_eq!(point["index"].number(), i as f64);
            assert_eq!(matches!(point["measurements"]["tx"], Json::Null), i == 29);
        }
    }
}

#[test]
fn issue_1266_sim_csv_print_times_are_independent_of_wave_recordings() {
    let b = Case::new();
    b.write(
        "grid.sp",
        "* nonzero bias\nV1 a 0 PWL(0 0.5 1u 1)\nR1 a b 1k\nR2 b 0 1k\nC1 b 0 1p\n.tran 100n 1u\n.end",
    );
    let sim = ["sim", "grid.sp", "--probe", "v(b)"];
    let csv = b.run(&sim, 0);
    assert_eq!(csv.lines().count(), 11);
    for wave in [
        &[][..],
        &["-o", "grid.raw"],
        &["-o", "grid.zwf"],
        &["--wave-out", "grid.zwf"],
    ] {
        b.run(&[&sim[..], &["-o", "grid.csv"], wave].concat(), 0);
        assert_eq!(b.read("grid.csv"), csv, "{wave:?}");
        b.run(
            &["check", "--netlist", "grid.sp", "--golden-csv", "grid.csv"],
            0,
        );
    }
    let start = b.run(
        &[
            "wave", "query", "grid.zwf", "--probe", "v(b)", "--start", "0", "--end", "0",
        ],
        0,
    );
    assert_eq!(start.lines().nth(1), Some("0,0.25"));
}

#[test]
fn issue_1266_recorded_jump_limits_do_not_add_csv_samples_on_replay() {
    let b = Case::new();
    for delay in ["500n", "505n"] {
        b.write(
            "jump.sp",
            &format!(
                "* on or between print times
Vbias b 0 1
V1 x b AM(0 1 0.5 10k 100k {delay} 0 90)
R1 x 0 1k
.tran 10n 1u 0 100n
.end"
            ),
        );
        let sim = ["sim", "jump.sp", "--probe", "v(x)"];
        let expected = b.run(&sim, 0);
        let record = [
            "-o",
            "jump.csv",
            "-o",
            "jump.zwf",
            "--incremental",
            "--cache-dir",
            delay,
        ];
        for extra in [&[][..], &["--verify-cold"]] {
            b.run(&[&sim[..], &record, extra].concat(), 0);
            assert_eq!(b.read("jump.csv"), expected, "{delay} {extra:?}");
        }
    }
}

#[test]
fn issue_1279_pmic_only_binds_declared_limits() {
    let b = Case::new();
    b.write(
        "load.sp",
        "* output stays outside the band after the step
V1 s 0 1
R1 s out 0.1
C1 out 0 1n
I1 out 0 PULSE(0 0.5 1u 10n 10n 100u 200u)
.tran 10n 10u
.end",
    );
    for (limits, exit, status) in [
        ("{}", 0, "COMPLETED"),
        (r#"{"max_undershoot_v":0.1}"#, 0, "PASS"),
        (r#"{"max_undershoot_v":0.01}"#, 1, "FAIL"),
        (r#"{"max_settling_s":0.001}"#, 5, "INCONCLUSIVE"),
    ] {
        b.write("pmic.json", &format!(r#"{{"schema":"zams.pmic/1","tests":[{{"kind":"load_step","name":"ls","netlist":"load.sp",
            "probe":"v(out)","target":1,"band":0.01,"start":1e-6,"limits":{limits}}}]}}"#));
        let args = ["study", "pmic", "pmic.json"];
        assert!(b.run(&args, exit).contains("ls.max_settling_s null s"));
        let doc = b.doc(&args, exit);
        assert_eq!(doc["status"].string(), status);
        assert_eq!(doc["checks"].array().len(), 3);
        for check in doc["checks"].array() {
            let name = check["name"].string().strip_prefix("ls.").unwrap();
            assert_eq!(
                matches!(check["binding"], Json::True),
                limits.contains(name)
            );
            if name == "max_settling_s" {
                assert!(matches!(check["value"], Json::Null));
            }
        }
    }
}

#[test]
fn issue_1280_branch_study_retains_cosim_metrics_checks_and_artifacts() {
    for (limits, exit, status) in [
        ("", 5, "INCONCLUSIVE"),
        (r#","setup_ps":0"#, 0, "PASS"),
        (r#","hold_ps":1"#, 1, "FAIL"),
        (r#","hold_ps":1,"report_only":true"#, 0, "COMPLETED"),
    ] {
        let b = timing(false, limits);
        let mut measures = String::from(".meas tran vpk max v(d)\n");
        if exit == 5 {
            measures.push_str(".meas tran tlate when v(d)=0.5 rise=4\n");
        }
        b.write(
            "edges.sp",
            &b.read("edges.sp").replace(".end", &(measures + ".end")),
        );
        b.doc(
            &[
                COSIM,
                &[
                    "--digital-backend",
                    "icarus",
                    "--threads",
                    "1",
                    "--save-at",
                    "0ps",
                    "--save-state",
                    "parent.ckp",
                ],
            ]
            .concat(),
            exit,
        );
        b.write("empty.dtl", "#zams.dtl/1 tick_fs=1000\n");
        b.write("study.json", r#"{"schema":"zams.branches/1","checkpoint":"parent.ckp",
            "cosim":{"--netlist":"edges.sp","--sv":"dut.sv","--top":"dut","--connect":"map.json","--digital-backend":"icarus"},
            "branches":[{"name":"base","stim":"empty.dtl"},{"name":"copy","stim":"empty.dtl"}]}"#);
        let doc = b.doc(
            &[
                "study",
                "branches",
                "study.json",
                "--out",
                "out",
                "--threads",
                "2",
            ],
            exit,
        );
        assert_eq!(doc["status"].string(), status);
        assert_eq!(doc["runs"].array().len(), 2);
        for (i, run) in doc["runs"].array().iter().enumerate() {
            let name = ["base", "copy"][i];
            assert_eq!(run["name"].string(), name);
            let child = parse(&b.read(&format!("out/{name}/result.json")));
            let metrics = run["metrics"].array();
            assert_eq!(
                metrics.len(),
                child["runs"].array()[0]["metrics"].array().len()
            );
            let value = |key| &metrics.iter().find(|m| m["name"].string() == key).unwrap()["value"];
            assert_eq!(value("vpk").number(), 1.);
            if exit == 5 {
                assert!(matches!(value("tlate"), Json::Null));
            }
            let checks: Vec<_> = doc["checks"]
                .array()
                .iter()
                .filter(|c| c["point"].number() == i as f64)
                .collect();
            assert_eq!(checks.len(), child["checks"].array().len());
            for (check, original) in checks.iter().zip(child["checks"].array()) {
                assert_eq!(check["branch"].string(), name);
                assert_eq!(check["name"].string(), original["name"].string());
                assert_eq!(check["status"].string(), original["status"].string());
                assert_eq!(
                    matches!(check["binding"], Json::True),
                    status != "COMPLETED"
                );
            }
        }
        b.artifacts(
            &doc,
            &[
                "out/base/cosim.zwf",
                "out/base/cosim.events",
                "out/base/cosim.fst",
                "out/copy/cosim.zwf",
                "out/copy/cosim.events",
                "out/copy/cosim.fst",
            ],
        );
    }
}

const INPUT: (i32, &str) = (3, "INPUT");
const EXECUTION: (i32, &str) = (4, "EXECUTION");

impl Case {
    fn error(&self, args: &[&str], (exit, code): (i32, &str), detail: &str) {
        let doc = self.doc(args, exit);
        assert_eq!(doc["status"].string(), "ERROR");
        let error = &doc["diagnostics"].array()[0];
        assert_eq!(error["code"].string(), code, "{error:?}");
        assert!(error["message"].string().contains(detail), "{error:?}");
    }
}

// The operating point exists. The ramp crosses the log domain boundary at 5 ns.
const BREAKDOWN: &str = "* ramp
V1 a 0 PWL(0 0 10n 1)
B1 x 0 V={ln(0.5-v(a))}
R1 x 0 1k
.tran 1n 10n
.end";

#[test]
fn transient_commands_distinguish_solve_failures_from_input_errors() {
    let b = Case::new();
    let deck = "* floating y
.param r=1k
V1 in 0 PULSE(0 1 1n 1n 1n 5n 10n)
R1 in out {r}
Rload out 0 1k
C1 out y 1p
C2 y 0 1p
.tran 0.1n 10n
.end";
    let commands = [
        &["delta", "d.sp", "d.sp"][..],
        &[
            "fork", "campaign", "d.sp", "--at", "2n", "--branch", "r=2k", "--probe", "v(out)",
        ],
        &[
            "eye",
            "d.sp",
            "--probe",
            "v(out)",
            "--ui",
            "1n",
            "--bits",
            "0101010101",
            "--threshold",
            "0.25",
        ],
        &["pmic", "--sens", "d.sp", "--start", "5n"],
    ];
    b.write("d.sp", deck);
    for args in commands {
        b.error(args, EXECUTION, "singular");
    }
    // Fail during integration after a successful DC startup.
    let bad_step = deck.replace(
        "C2 y 0 1p",
        "Ry y 0 1meg\nB1 x 0 V={ln(0.5-v(in))}\nR2 x 0 1k",
    );
    b.write("d.sp", &bad_step);
    b.error(commands[2], EXECUTION, "transient failure");
    b.error(
        &[commands[3], &["--source", "V1"]].concat(),
        EXECUTION,
        "transient failure",
    );
    // A parameter name resembling a diagnostic must still be an input error.
    b.write("d.sp", &deck.replace(".end", "Ry y 0 1meg\n.end"));
    b.error(
        &[
            "fork",
            "campaign",
            "d.sp",
            "--at",
            "2n",
            "--branch",
            "singular=2k",
        ],
        INPUT,
        "unknown sweep parameter",
    );
    b.write("d.sp", &deck.replace(".tran 0.1n 10n\n", ""));
    for args in commands {
        b.error(args, INPUT, ".tran");
    }
}

#[test]
fn issue_1290_emir_distinguishes_invalid_inputs_from_dc_and_transient_failures() {
    let b = Case::new();
    b.write("wire.dspf", "Rwire a b 0.1 W=1u layer=M1\n");
    let args = ["emir", "rail.sp", "--dspf", "wire.dspf", "--pad", "a"];
    b.write("rail.sp", "* conflict\nV1 a 0 1\nV2 a 0 2\n.end");
    b.error(&args, EXECUTION, "singular");
    let audit = ["emir", "rail.sp", "--thermal-audit"];
    b.error(&audit, EXECUTION, "singular");
    let missing = [&args[..], &["--limits", "missing.toml"]].concat();
    b.error(&missing, INPUT, "missing.toml");
    b.write("rail.sp", BREAKDOWN);
    b.error(&args, EXECUTION, "transient failure");
    b.write(
        "rail.sp",
        &b.read("ok.sp").replace(".end", ".option trtol=-1\n.end"),
    );
    b.error(&args, INPUT, "invalid step control");
}

const EMIR_RAIL: &[&str] = &["emir", "rail.sp", "--dspf", "wire.dspf", "--pad", "a"];

fn grounded_rail() -> Case {
    let b = Case::new();
    b.write("wire.dspf", "Rwire a 0 1 W=1u layer=M1\n");
    b
}

#[test]
fn issue_1290_emir_amg_transient_starts_with_a_dc_solve() {
    let b = grounded_rail();
    let args = [EMIR_RAIL, &["--solver", "amg"]].concat();
    // Both currents are finite. Their sum overflows in the initial DC residual.
    b.write(
        "rail.sp",
        "* rail\nI1 0 a 1e308\nI2 0 a 1e308\n.tran 1n 10n\n.end",
    );
    b.error(&args, EXECUTION, "non-finite DAE residual");
    b.write(
        "rail.sp",
        "* rail\nI1 0 a 1m\n.option method=be\n.tran 1n 10n\n.end",
    );
    b.error(&args, INPUT, "uses TR-BDF2 from DC");
}

#[test]
fn issue_1290_emir_sensitivity_rejects_invalid_inputs_before_and_after_solving() {
    let b = grounded_rail();
    let args = [EMIR_RAIL, &["--sens"]].concat();
    for analysis in ["", ".tran 1n 10n"] {
        b.write("rail.sp", &format!("* idle\nI1 0 a 0\n{analysis}\n.end"));
        b.error(&args, INPUT, "--sens requires a nonzero hotspot");
    }
    for wave in ["0 1m 0 2m", "0 1m 1n 1m 1n 2m"] {
        b.write(
            "rail.sp",
            &format!("* jump\nI1 0 a pwl({wave} 10n 3m)\nC1 a 0 1p\n.tran 1n 10n\n.end"),
        );
        b.error(&args, INPUT, "without jumps");
    }
    b.write("rail.sp", "* load\nI1 0 a 1m\n.end");
    b.write(
        "wire.dspf",
        "Rwire a 0 1 W=1u layer=M1\nRbad a a 1 W=1u layer=M1\n",
    );
    b.error(&args, INPUT, "distinct ends");
}

#[cfg(unix)]
#[test]
fn issue_1290_emir_report_write_failure_is_output() {
    let b = grounded_rail();
    b.write("rail.sp", "* load\nI1 0 a 1m\n.end");
    // An unconnected socket fails on write without triggering the broken-pipe special case.
    let socket = std::os::unix::net::UnixDatagram::unbound().unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .args(EMIR_RAIL)
        .stdout(std::os::fd::OwnedFd::from(socket))
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(6), "{out:?}");
}

#[test]
fn issue_1290_pmic_validates_each_test_before_solving() {
    let b = Case::new();
    let args = ["study", "pmic", "pmic.json"];
    b.write("pmic.json", r#"{"schema":"zams.pmic/1","tests":[
        {"kind":"load_step","name":"first","netlist":"ok.sp","probe":"v(a)","target":1,"band":0.1},
        {"kind":"load_step","name":"next","netlist":"rail.sp","probe":"v(a)","target":1,"band":0.1}]}"#);
    b.write("rail.sp", BREAKDOWN);
    b.error(&args, EXECUTION, "transient failure");
    b.write("rail.sp", "* wrong node\nV1 b 0 1\n.tran 1n 10n\n.end");
    b.error(&args, INPUT, "unknown probe");

    b.write(
        "pmic.json",
        r#"{"schema":"zams.pmic/1","tests":[
        {"kind":"soa","name":"stress","netlist":"rail.sp",
         "devices":[{"name":"V1","voltage":"v(a)","max_v":2}]}]}"#,
    );
    b.write("rail.sp", BREAKDOWN);
    b.error(&args, EXECUTION, "transient failure");
    b.write(
        "pmic.json",
        r#"{"schema":"zams.pmic/1","tests":[
        {"kind":"psrr","name":"supply","netlist":"rail.sp",
         "source":"V1","probe":"v(a)","frequencies":[1000]}]}"#,
    );
    b.write("rail.sp", "* conflict\nV1 a 0 1\nV2 a 0 2\n.end");
    b.error(&args, EXECUTION, "singular");
}

#[test]
fn issue_1290_periodic_psrr_distinguishes_drive_and_orbit_errors() {
    let b = Case::new();
    let args = ["study", "pmic", "pmic.json"];
    let plan = r#"{"schema":"zams.pmic/1","tests":[
        {"kind":"psrr","name":"supply","netlist":"rail.sp","period":"1u",
         "source":"Vin","probe":"v(out)","frequencies":[1000]}]}"#;
    // Rbad has no voltage drop and turns negative only during the orbit.
    b.write(
        "rail.sp",
        "* rail
Vin in 0 sin(1 2 1meg)
R1 in out 1k
C1 out 0 1n
Rbad out out r='1k*v(in)'
.tran 10n 2u
.end",
    );
    b.write("pmic.json", &plan.replace("Vin", "R1"));
    b.error(&args, INPUT, "unknown independent PAC source");
    b.write("pmic.json", plan);
    b.error(&args, EXECUTION, "rbad: behavioral resistance");
}

#[test]
fn issue_1290_cosim_sweep_keeps_point_and_peer_error_classes() {
    let b = timing(false, "");
    let args = [COSIM, &["--sweep", "--digital-backend", "icarus"]].concat();
    let sweep = b
        .read("edges.sp")
        .replace(".end", ".param k=0\n.step param k list 0 1");
    b.write(
        "edges.sp",
        &format!("{sweep}\n.if (k>0)\nVconflict vdd 0 2\n.endif\n.end"),
    );
    b.error(
        &args,
        EXECUTION,
        "cosim sweep point 1: structurally singular",
    );
    b.write(
        "edges.sp",
        &format!("{sweep}\n.if (k<1)\nRextra extra 0 1k\n.endif\n.end"),
    );
    let probe = [&args[..], &["--probe", "v(extra)"]].concat();
    b.error(&probe, INPUT, "cosim sweep point 1: unknown cosim probe");
    b.write(
        "dut.sv",
        &SV.replace(
            "endmodule",
            r#"initial #55 $fatal(1, "abort sweep"); endmodule"#,
        ),
    );
    b.error(&args, EXECUTION, "cosim sweep point 0: SV stopped");
}

#[test]
fn issue_1290_rf_sweeps_report_singular_solves() {
    let b = Case::new();
    b.write(
        "pa.sp",
        "* conflict
P1 in 0 port=1 z0=50
P2 out 0 port=2 z0=50
R1 in out 50
Vdd a 0 1
V2 a 0 2
.hb 1g 5
.end",
    );
    b.write(
        "plan.json",
        r#"{"schema":"zams.rfic/1","tests":[{"name":"amp","netlist":"pa.sp",
        "kind":"pa","f1_hz":"1g","pin_dbm":0,"supply":"Vdd","gamma":[[0,0]]}]}"#,
    );
    for args in [
        &["study", "rfic", "plan.json"][..],
        &["rf", "pa.sp", "--engine", "hb", "--load-pull"],
        &["rf", "pa.sp", "--engine", "hb", "--hot-s", "--pin-dbm", "0"],
        &[
            "rf", "pa.sp", "--engine", "qphb", "--ip3", "1.01g", "--rs", "50", "--rl", "50",
        ],
    ] {
        b.error(args, EXECUTION, "singular");
    }
}

#[test]
fn issue_1290_load_pull_preserves_hb_errors_with_load_context() {
    let b = Case::new();
    let pa = "* two ports
P1 in 0 port=1 z0=50
P2 out 0 port=2 z0=50
R1 in out 50
Vdd a 0 1";
    let args = ["rf", "pa.sp", "--engine", "hb", "--load-pull", "0.5"];
    // The retained harmonics fit, but the solver's verification grid overflows.
    b.write("pa.sp", &format!("{pa}\n.end"));
    b.error(
        &[&args[..], &["--f1", "1e305"]].concat(),
        INPUT,
        "Gamma (0.5, 0): harmonic balance frequency grid overflow",
    );
    b.write(
        "plan.json",
        r#"{"schema":"zams.rfic/1","tests":[{"name":"amp","netlist":"pa.sp",
        "kind":"pa","f1_hz":"1e305","pin_dbm":0,"supply":"Vdd","loads_ohm":[[50,0]]}]}"#,
    );
    b.error(
        &["study", "rfic", "plan.json"],
        INPUT,
        "load (50, 0) ohm: harmonic balance frequency grid overflow",
    );
    b.write("pa.sp", &format!("{pa}\nV2 a 0 2\n.end"));
    b.error(
        &[&args[..], &["--f1", "1g"]].concat(),
        EXECUTION,
        "Gamma (0.5, 0): structurally singular",
    );
}

#[test]
fn issue_1290_pll_checks_harmonic_bounds_before_pump_startup() {
    let b = Case::new();
    b.write("pll.json", include_str!("../v0300/plla.json"));
    b.write("pllf.sp", include_str!("../v0300/pllf.sp"));
    b.write(
        "pllp.sp",
        "* conflict\nVsense a 0 0\nV2 a 0 1\n.tran 1n 1u\n.end",
    );
    for (k, class, detail) in [
        ("0", INPUT, "--harmonics"),
        ("1", EXECUTION, "singular"),
        ("31", EXECUTION, "singular"),
        ("32", INPUT, "--harmonics"),
    ] {
        b.error(
            &["rf", "--pll-noise", "pll.json", "--harmonics", k],
            class,
            detail,
        );
    }
}

#[test]
fn issue_1290_pll_validates_each_deck_before_solving() {
    let b = Case::new();
    let args = ["rf", "--pll-noise", "pll.json"];
    let spec = include_str!("../v0300/plla.json");
    b.write("pll.json", spec);
    for (name, deck) in [
        ("pllf.sp", include_str!("../v0300/pllf.sp")),
        ("pllp.sp", include_str!("../v0300/pllp.sp")),
        ("vc30.sp", include_str!("../v0300/vc30.sp")),
    ] {
        b.write(name, &deck.replace(".end", "V1 a 0 1\nV2 a 0 2\n.end"));
        b.error(&args, EXECUTION, "singular");
        b.write(name, deck);
    }
    let bad_grid = [&args[..], &["--harmonics", "bad"]].concat();
    b.error(&bad_grid, INPUT, "invalid digit");
    b.write(
        "pll.json",
        &spec.replacen('{', r#"{"vco_probe":"v(missing)","#, 1),
    );
    b.error(&args, INPUT, "unknown probe");
}

#[test]
fn issue_1293_dotted_nets_keep_unambiguous_public_names() {
    let b = Case::new();
    let cell = "* literal dots in subcircuit and root
.subckt cell a b
R1 a vp.n1 1k
R2 vp.n1 b 1k
.ends
V1 in 0 SIN(1 0.5 1k)
X1 in 0 cell
R9 in q.r 1k
C9 q.r 0 1n";
    b.write(
        "net.sp",
        &format!("{cell}\n.tran 0.1m 1m\n.four 1k v(q.r) v(q.r,x1.vp.n1)\n.end"),
    );
    let op = b.run(&["op", "net.sp"], 0);
    assert!(op.lines().next().unwrap().contains("v(x1.vp.n1)"), "{op}");
    let doc = b.doc(
        &["net.sp", "-o", "net.zwf", "-o", "net.raw", "-o", "net.csv"],
        0,
    );
    assert!(b
        .read("net.csv")
        .lines()
        .next()
        .unwrap()
        .contains("v(x1.vp.n1)"));
    assert!(
        String::from_utf8_lossy(&fs::read(b.0.join("net.raw")).unwrap()).contains("v(x1.vp.n1)")
    );
    let runs = doc["runs"].array();
    assert!(runs[0]["table"]["columns"]
        .array()
        .iter()
        .any(|c| c["name"].string() == "v(x1.vp.n1)"));
    assert!(runs[1]["results"]["h1(v(q.r))"].number() > 0.49);
    assert!(runs[1]["results"]["h1(v(q.r,x1.vp.n1))"].number() > 0.24);
    let start = b.run(
        &[
            "wave",
            "query",
            "net.zwf",
            "--probe",
            "v(x1.vp.n1)",
            "--start",
            "0",
            "--end",
            "0",
        ],
        0,
    );
    assert_eq!(start.lines().nth(1), Some("0,0.5"));
    b.write("ctl.sp", &format!("{cell}\n.control\nop\nprint v(x1.vp.n1)\nlet half = v(x1.vp.n1)\nprint half\n.endc\n.end"));
    let control = b.doc(&["ctl.sp"], 0);
    assert!(control["diagnostics"].array().is_empty());
    assert!(control["summary"]["console"].string().contains("half = 5."));

    // Declare the top-level literal explicitly. Without the global,
    // X1.vp.n1 is a connection to the child (issue 1433).
    b.write(
        "overlap.sp",
        &format!("{cell}\n.global X1.vp.n1\nR3 in X1.vp.n1 1k\nR4 X1.vp.n1 0 2k\n.end"),
    );
    let op = b.run(&["op", "overlap.sp"], 0);
    assert!(op.contains("v(x1%2evp%2en1),v(x1.vp%2en1)"), "{op}");
    assert!(op.contains(",0.6666666666666666,0.5,"), "{op}");
}

#[test]
fn issue_1301_direct_ac_device_columns_match_standalone_ac() {
    let b = Case::new();
    for save in [
        ".save v(x) @rd[i] @m1[id] @m1[vgs] @m1[gm]",
        ".save all\n.option savecurrents",
    ] {
        b.write(
            "ac.sp",
            &format!(
                "* AC device vectors
Vd d 0 3
Vg g 0 1.5 AC 1
Rd d x 1k
M1 x g 0 0 mm w=10u l=1u
.model mm nmos level=1 vto=0.7 kp=100u
{save}
.ac lin 1 1k 1k
.end"
            ),
        );
        let columns = |doc: &Json| {
            doc["runs"].array()[0]["table"]["columns"]
                .array()
                .iter()
                .map(|column| column["name"].string().to_owned())
                .collect::<Vec<_>>()
        };
        let expected = columns(&b.doc(&["ac", "ac.sp"], 0));
        assert!(expected.iter().any(|s| s == "real(i(@m1[id]))"));
        let direct = b.doc(&["ac.sp", "-o", "ac.json"], 0);
        assert_eq!(columns(&direct), expected);
        assert_eq!(columns(&parse(&b.read("ac.json"))), expected);
    }
}

#[test]
fn json_aliases_and_run_previews_preserve_failures() {
    let b = Case::new();
    b.write("many.sp", "* sweep\n.param gain_s=0\n.step param gain_s 0 30 1\nV1 a 0 {gain_s}\nR1 a 0 1k\n.tran 1n 2n\n.assert v(a) max=29\n.end");
    let j = b.doc(&["sim", "many.sp", "--probe", "v(a)", "-o", "all.json"], 1);
    assert_eq!(j["runs"].array().len(), 20);
    assert_eq!(j["runs"].array()[0]["index"].number(), 30.);
    assert_eq!(j["total_rows"].number(), 31.);
    assert!(matches!(j["truncated"], Json::True));
    let full = parse(&b.read("all.json"));
    assert_eq!(full["runs"].array().len(), 31);
    assert!(matches!(full["truncated"], Json::False));
    b.run(
        &["sim", "ok.sp", "--probe", "v(a)", "--wave-out", "out.zwf"],
        0,
    );
    for args in [
        &["op", "ok.sp"][..],
        &["dc", "ok.sp", "--probe", "v(a)"],
        &["sim", "ok.sp", "--probe", "v(a)"],
        &["wave", "query", "out.zwf", "--probe", "v(a)"],
    ] {
        b.doc(args, 0);
        for retired in [["--json-out", "-"], ["--format", "json"]] {
            assert!(b.run(&[args, &retired].concat(), 2).is_empty());
        }
    }
    for (output, exit) in [(&[][..], 2), (&["--out", "export.csv"], 0)] {
        let j = b.doc(
            &[
                &["wave", "export", "out.zwf", "--format", "csv"][..],
                output,
            ]
            .concat(),
            exit,
        );
        assert!(matches!(&j["summary"],Json::Object(o) if !o.contains_key("text")));
        assert_eq!(
            j["artifacts"].array().len(),
            usize::from(!output.is_empty())
        );
    }
}

#[test]
fn direct_commands_distinguish_solve_input_and_output_errors() {
    let b = Case::new();
    let conflict = "* inconsistent circuit
V1 a 0 1 AC 1
V2 a 0 2
R1 a b {agauss(1000,1,1)}
Vprobe b c 0
R2 c 0 1k
P1 out 0 port=1 z0=50
R3 out 0 1k
.ac lin 2 1k 2k
.stb Vprobe lin 2 1k 2k
.sp lin 2 1k 2k
.tf v(a) V1
.noise V(b) V1 lin 2 1k 2k
.xf V(b) lin 2 1k 2k
.param rr=1k
Vn d e 0
Rd d 0 1k
Re e 0 1k
P2 out2 0 port=2 z0=50
R4 out2 0 {rr}
.tran 1n 10n
.end
";
    b.write("conflict.sp", conflict);
    let driven = conflict.replace(".end", "Vsin s 0 SIN(0 1 1k)\nRs s 0 1k\n.end");
    b.write("hb_bad.sp", &driven);
    b.write("hb_ok.sp", &driven.replace("V2 a 0 2", ""));
    b.write(
        "mismatch.sp",
        "* mismatch\nV1 a 0 1 ac 1\nV2 a 0 2\nR1 a 0 {agauss(1000,1,1)}\n.ac lin 2 1k 2k\n.end",
    );
    for args in [
        &["ac", "conflict.sp", "--probe", "v(a)"][..],
        &[
            "dc",
            "conflict.sp",
            "--probe",
            "v(a)",
            "--source",
            "V1",
            "--start",
            "0",
            "--stop",
            "2",
            "--step",
            "1",
        ],
        &["noise", "conflict.sp"],
        &[
            "hb",
            "hb_bad.sp",
            "--fund",
            "1k",
            "--harmonics",
            "3",
            "--probe",
            "v(s)",
            "--spectrum",
        ],
        &[
            "rf",
            "conflict.sp",
            "--f1",
            "1k",
            "--p1db",
            "--rs",
            "50",
            "--rl",
            "50",
        ],
        &["ac", "--xf", "conflict.sp"],
        &["dc", "--tf", "conflict.sp"],
        &["mismatch", "dc", "mismatch.sp", "--probe", "v(a)"],
        &["mismatch", "ac", "mismatch.sp", "--probe", "v(a)"],
        &["stb", "conflict.sp", "--diff-probes", "Vprobe,Vn"],
        &[
            "sens",
            "conflict.sp",
            "--analysis",
            "tran",
            "--probe",
            "v(b)",
        ],
        &["sens", "conflict.sp", "--design", "rr", "--probe", "v(a)"],
        &["sp", "conflict.sp"],
        &["stb", "conflict.sp"],
        &["sens", "conflict.sp", "--probe", "v(a)"],
        &["ac", "--pz", "conflict.sp"],
        &[
            "sim",
            "--soa",
            "conflict.sp",
            "--probe",
            "v(a)",
            "--limit",
            "4",
        ],
        &["pss", "conflict.sp", "--period", "10n", "--probe", "v(a)"],
    ] {
        b.doc(args, 4);
    }
    b.doc(
        &[
            "pss",
            "--poincare",
            "missing.sp",
            "--period",
            "10n",
            "--probe",
            "v(a)",
        ],
        3,
    );
    b.write("ports.sp", &conflict.replace("V2 a 0 2", ""));
    b.run(&["op", "ok.sp", "-o", "data.raw"], 0);
    // Keep an invalid parent as a portable fallback when the process
    // can bypass directory permissions.
    check_unwritable_destinations(&b, "data.raw/out.raw", "data.raw/out.zwf", "data.raw/dir");
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        let dir = b.0.join("readonly");
        fs::DirBuilder::new().mode(0o555).create(&dir).unwrap();
        if fs::File::create(dir.join("probe")).is_err() {
            check_unwritable_destinations(&b, "readonly/out.raw", "readonly/out.zwf", "readonly");
        }
    }
    b.run(
        &["sim", "ok.sp", "--probe", "v(a)", "--wave-out", "wave.zwf"],
        0,
    );
    for args in [
        &["op", "ok.sp", "--raw-out", "missing/a.raw"][..],
        &["sp", "ports.sp", "--touchstone", "missing/out.s2p"],
        &[
            "sim",
            "ok.sp",
            "--probe",
            "v(a)",
            "--save-state",
            "missing/state",
        ],
        &[
            "wave",
            "query",
            "wave.zwf",
            "--probe",
            "v(a)",
            "--out",
            "missing/out.csv",
        ],
    ] {
        b.doc(args, 6);
    }
    let b = timing(false, "");
    b.doc(&[COSIM, &["-o", "missing/cosim.zwf"]].concat(), 6);
    b.write(
        "edges.sp",
        &b.read("edges.sp")
            .replace(".end", "Vconflict vdd 0 2\n.end"),
    );
    b.doc(COSIM, 4);
}

fn check_unwritable_destinations(b: &Case, raw: &str, wave: &str, campaign: &str) {
    for args in [
        &["noise", "ports.sp"][..],
        &[
            "hb",
            "hb_ok.sp",
            "--fund",
            "1k",
            "--harmonics",
            "3",
            "--probe",
            "v(s)",
            "--spectrum",
        ],
        &["sp", "ports.sp"],
        &["stb", "ports.sp"],
        &[
            "mc",
            "--netlist",
            "ports.sp",
            "--analysis",
            "dc",
            "--probe",
            "v(a)",
            "--runs",
            "2",
            "--seed",
            "7",
        ],
    ] {
        b.doc(&[args, &["-o", raw]].concat(), 6);
    }
    b.doc(&["wave", "import", "data.raw", "--out", wave], 6);
    b.doc(
        &[
            "study",
            "mc",
            "--netlist",
            "ports.sp",
            "--analysis",
            "dc",
            "--probe",
            "v(a)",
            "--campaign",
            campaign,
            "--seed",
            "7",
            "--runs",
            "2",
        ],
        6,
    );
}

#[test]
fn study_uses_complete_corner_results_before_bounding_stdout() {
    let b = Case::new();
    b.write("many.sp", "* sweep\n.step param k 0 30 1\nV1 a 0 {k}\nR1 a 0 1k\n.tran 1n 2n\n.assert v(a) max=29\n.end");
    let j = b.doc(
        &[
            "study",
            "sim",
            "--corner",
            "A=many.sp",
            "--corner",
            "B=many.sp",
            "--probe",
            "v(a)",
            "-o",
            "all.json",
        ],
        1,
    );
    assert_eq!(j["runs"].array().len(), 20);
    assert_eq!(j["total_rows"].number(), 62.);
    assert_eq!(j["runs"].array()[0]["index"].number(), 30.);
    assert_eq!(j["runs"].array()[1]["index"].number(), 61.);
    assert_eq!(parse(&b.read("all.json"))["runs"].array().len(), 62);
}

#[test]
fn deck_errors_overwrite_stale_json_even_before_planning() {
    let b = Case::new();
    b.write("bad.sp", "* bad\nV1 a 0 1\nV2 a 0 2\n.op\n.end");
    for (args, code) in [
        (&["missing.sp", "-o", "fail.json"][..], 3),
        (&["ok.sp", "--bad", "-o", "fail.json"], 2),
        (&["ok.sp", "--bad", "--out=fail.json"], 2),
        (&["bad.sp", "-ofail.json"], 4),
    ] {
        b.write("fail.json", "stale");
        b.run(args, code);
        let doc = parse(&b.read("fail.json"));
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(doc["status"].string(), "ERROR");
        assert!(!doc["diagnostics"].array().is_empty());
        assert_eq!(doc["exit_code"].number(), f64::from(code));
    }
}

#[test]
fn study_mc_specs_cannot_mask_failed_solves() {
    let b = Case::new();
    b.write("all.sp", "* singular\nV1 a 0 1\nV2 a 0 2\nR1 a 0 1k\n.end");
    b.write(
        "some.sp",
        "* sampled\n.param x=agauss(0,1,1)\nV1 a 0 {x}\n.if (x > 1.4)\nVbad a 0 -1\n.endif\nR1 a 0 1k\n.end",
    );
    for (dir, failures) in [("all", 64.), ("some", 10.)] {
        let deck = format!("{dir}.sp");
        let args = [
            "study",
            "mc",
            "--netlist",
            &deck,
            "--analysis",
            "dc",
            "--probe",
            "v(a)",
            "--campaign",
            dir,
            "--seed",
            "7",
            "--runs",
            "64",
            "--spec",
            "v(a) < 10",
        ];
        for doc in [
            b.doc(&args, 4),
            b.doc(&[&args[..], &["--resume"]].concat(), 4),
        ] {
            assert_eq!(doc["status"].string(), "ERROR");
            assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "EXECUTION");
            let overall = &doc["summary"]["overall"];
            assert_eq!(overall["solver_failures"].number(), failures);
            assert_eq!(overall["yield"].number(), 1. - failures / 64.);
        }
    }
}

#[test]
fn issue_844_invalid_check_manifest_emits_one_error_document() {
    let b = Case::new();
    b.write("broken.json", "{");
    let j = b.doc(&["check", "--manifest", "broken.json"], 3);
    assert_eq!(j["command"].string(), "check");
    assert_eq!(j["status"].string(), "ERROR");
    assert_eq!(j["diagnostics"].array()[0]["code"].string(), "INPUT");
    assert!(j["runs"].array().is_empty());
}

#[test]
fn issue_1023_json_export_needs_a_file_for_the_converted_data() {
    let b = Case::new();
    b.run(&["ok.sp", "-o", "in.zwf"], 0);
    for format in ["csv", "raw", "npy", "psfascii"] {
        let args = ["wave", "export", "in.zwf", "--format", format];
        for out in [&[][..], &["--out", "-"]] {
            let j = b.doc(&[&args[..], out].concat(), 2);
            assert_eq!(j["status"].string(), "ERROR");
            assert!(j["diagnostics"].array()[0]["message"]
                .string()
                .contains("--out"));
            assert!(j["artifacts"].array().is_empty());
        }
        let file = format!("out.{format}");
        let j = b.doc(&[&args[..], &["--out", &file]].concat(), 0);
        assert_eq!(j["summary"]["format"].string(), format);
        assert_eq!(j["artifacts"].array().len(), 1);
        assert!(fs::metadata(b.0.join(&file)).unwrap().len() > 0);
    }
    assert_eq!(
        b.run(&["wave", "export", "in.zwf", "--format", "csv"], 0),
        b.read("out.csv")
    );
}

#[test]
fn issue_1026_wave_reports_use_typed_rows_and_bound_stdout() {
    let b = Case::new();
    let file = fs::File::create(b.0.join("clock.zwf")).unwrap();
    let mut writer = zams_cli::xwf2::Writer::new(file, &["time_s".into(), "v(a)".into()]).unwrap();
    for i in 0..=4000 {
        writer.row(&[f64::from(i), f64::from(i % 2)]).unwrap();
    }
    writer.finish().unwrap();
    let find = [
        "wave",
        "find",
        "clock.zwf",
        "--probe",
        "v(a)",
        "--cross",
        "0.5",
    ];
    let preview = b.doc(&find, 0);
    assert!(matches!(&preview["summary"], Json::Object(o) if !o.contains_key("text")));
    let table = &preview["runs"].array()[0]["table"];
    assert_eq!(table["total_rows"].number(), 4000.);
    assert!(matches!(table["truncated"], Json::True));
    assert_eq!(table["rows"].array().len(), 20);
    assert_eq!(table["columns"].array()[1]["unit"].string(), "s");
    let rows = table["rows"].array();
    assert_eq!(rows[0].at(0), 1.);
    assert_eq!(rows[0].at(1), 0.5);
    assert_eq!(rows[0].array()[2].string(), "rise");
    assert_eq!(rows[1].array()[2].string(), "fall");
    b.run(&[&find[..], &["-o", "all.json"]].concat(), 0);
    let full = parse(&b.read("all.json"));
    let table = &full["runs"].array()[0]["table"];
    assert!(matches!(table["truncated"], Json::False));
    assert_eq!(table["rows"].array().len(), 4000);
    assert_eq!(table["rows"].array()[3999].at(1), 3999.5);
    assert_eq!(b.run(&find, 0).lines().count(), 4001);

    let zoom = ["wave", "zoom", "clock.zwf", "--probe", "v(a)", "--start"];
    let j = b.doc(&[&zoom[..], &["0", "--end", "10"]].concat(), 0);
    let row = &j["runs"].array()[0]["table"]["rows"].array()[0];
    assert_eq!([row.at(0), row.at(1), row.at(2)], [11., 0., 1.]);
    let j = b.doc(&[&zoom[..], &["0.1", "--end", "0.9"]].concat(), 0);
    let row = j["runs"].array()[0]["table"]["rows"].array()[0].array();
    assert_eq!(row[0].number(), 0.);
    assert!(matches!((&row[1], &row[2]), (Json::Null, Json::Null)));
}

#[test]
fn issue_1026_four_deck_preserves_the_harmonic_table_in_the_envelope() {
    let b = Case::new();
    b.write(
        "rc.sp",
        include_str!("../../../../tests/fixtures/issues/1026/rc.sp"),
    );
    let args = [
        "wave",
        "four",
        "rc.sp",
        "--probe",
        "v(b)",
        "--fundamental",
        "250k",
    ];
    let j = b.doc(&args, 0);
    let table = &j["runs"].array()[0]["table"];
    b.run(&[&args[..], &["-o", "four.json"]].concat(), 0);
    let full = parse(&b.read("four.json"));
    let bare = &full["runs"].array()[0]["table"];
    assert_eq!(
        table["columns"].array()[1]["name"].string(),
        "fundamental_hz"
    );
    assert_eq!(table["rows"].array().len(), bare["rows"].array().len());
    let first = &table["rows"].array()[1];
    assert_eq!(first.array()[0].string(), "v(b)");
    assert_eq!(first.at(1), 250000.);
    assert_eq!(first.at(2), 1.);
    assert_eq!(first.at(4), bare["rows"].array()[1].at(4));
}

#[test]
fn issue_1001_transient_json_matches_the_full_csv_print_grid() {
    let b = Case::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1001/rc.sp");
    b.write("rc.sp", deck);
    b.run(&["rc.sp", "-o", "out.csv", "-o", "out.json"], 0);
    let full = parse(&b.read("out.json"));
    let run = &full["runs"].array()[0];
    let table = &run["table"];
    assert_eq!(run["points"].number(), 201.);
    assert_eq!(table["total_rows"].number(), 201.);
    assert!(matches!(table["truncated"], Json::False));
    let csv = b.read("out.csv");
    let mut lines = csv.lines();
    let names = table["columns"]
        .array()
        .iter()
        .map(|c| c["name"].string())
        .collect::<Vec<_>>();
    assert_eq!(names.join(","), lines.next().unwrap());
    assert_eq!(table["rows"].array().len(), 201);
    for row in table["rows"].array() {
        let fields = lines
            .next()
            .unwrap()
            .split(',')
            .map(|x| x.parse::<f64>().unwrap());
        assert!(row.array().iter().map(Json::number).eq(fields));
    }
    assert!(lines.next().is_none());
    let stdout = b.doc(&["rc.sp"], 0);
    let preview = &stdout["runs"].array()[0]["table"];
    assert_eq!(preview["rows"].array().len(), 20);
    assert_eq!(preview["total_rows"].number(), 201.);
    assert!(matches!(preview["truncated"], Json::True));
    b.write(
        "selected.sp",
        &deck.replace(
            ".end",
            ".print tran v(out)\n.meas tran peak max v(out)\n.end",
        ),
    );
    let j = b.doc(&["-b", "selected.sp", "-o", "selected.json"], 0);
    let preview = &j["runs"].array()[0]["table"];
    assert_eq!(preview["rows"].array().len(), 20);
    assert_eq!(preview["total_rows"].number(), 201.);
    assert!(matches!(preview["truncated"], Json::True));
    let full = parse(&b.read("selected.json"));
    let run = &full["runs"].array()[0];
    assert_eq!(run["table"]["columns"].array().len(), 2);
    assert_eq!(
        run["table"]["columns"].array()[1]["name"].string(),
        "v(out)"
    );
    assert_eq!(run["table"]["rows"].array().len(), 201);
    assert!(run["measurements"]["peak"].number() > 0.9);
}

impl Case {
    fn issue(id: &str) -> Self {
        let b = Self::new();
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/fixtures/issues")
            .join(id);
        for entry in fs::read_dir(dir).unwrap() {
            let entry = entry.unwrap();
            fs::copy(entry.path(), b.0.join(entry.file_name())).unwrap();
        }
        b
    }

    fn artifacts(&self, doc: &Json, files: &[&str]) {
        let artifacts = doc["artifacts"].array();
        assert_eq!(artifacts.len(), files.len(), "{artifacts:?} vs {files:?}");
        for file in files {
            let path = zams_api::clean_canonicalize(&self.0.join(file)).unwrap();
            let artifact = artifacts
                .iter()
                .find(|a| {
                    zams_api::clean_canonicalize(&self.0.join(a["path"].string())).unwrap() == path
                })
                .unwrap_or_else(|| panic!("missing {file} in {artifacts:?}"));
            let bytes = path.metadata().unwrap().len();
            assert!(bytes > 0);
            assert_eq!(artifact["bytes"].number(), bytes as f64);
            assert_eq!(artifact["format"].string(), path.extension().unwrap());
            assert_eq!(
                artifact["sha256"].string(),
                zams_cli::pdk_install::sha256_file(&path).unwrap()
            );
            assert!(matches!(artifact["complete"], Json::True));
        }
    }
}

#[test]
fn issue_1000_raw_artifacts_follow_successful_publication() {
    let b = Case::issue("1000");
    let noise = b.doc(
        &[
            "noise",
            "rc.sp",
            "--raw-out",
            "n.raw",
            "-o",
            "n.csv",
            "-o",
            "n.json",
        ],
        0,
    );
    for doc in [&noise, &parse(&b.read("n.json"))] {
        b.artifacts(doc, &["n.raw", "n.csv"]);
    }
    let failed = b.doc(
        &["noise", "rc.sp", "--probe", "v(nope)", "--raw-out", "n.raw"],
        3,
    );
    b.artifacts(&failed, &[]);
    b.artifacts(&noise, &["n.raw", "n.csv"]);
    let stb = b.doc(&["stb", "loop.sp", "--raw-out", "loop.raw"], 0);
    b.artifacts(&stb, &["loop.raw"]);
    let mc = b.doc(
        &[
            "mc",
            "rc.sp",
            "--probe",
            "v(out)",
            "--runs",
            "2",
            "--raw-out",
            "mc.raw",
        ],
        0,
    );
    b.artifacts(&mc, &["mc.raw"]);
}

#[test]
fn issue_1899_json_lists_each_published_raw_deck_manifest_and_reduction() {
    let publish = |threads| {
        let b = Case::new();
        b.write(
            "rc.sp",
            "* rc\nV1 in 0 AC 1 SIN(0 1 1meg)\nR1 in out 1k\nC1 out 0 1p\n.tran 0.1u 10u\n.end",
        );
        b.write(
            "port.sp",
            "* port\nP1 a 0 port=1 z0=50 dc=0\nR1 a b 1k\nC1 b 0 1p\n.end",
        );
        b.write(
            "net.sp",
            "* rc\nR1 a x 1k\nR2 x b 1k\nC1 x 0 1p\nC2 a 0 1p\nR3 b 0 1meg\n.end",
        );
        fs::create_dir(b.0.join("ex")).unwrap();
        let mut files = Vec::new();
        let mut check = |command: &str, paths: &[&str]| {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&b.0)
                .env("RAYON_NUM_THREADS", threads)
                .args(command.split_whitespace())
                .args(["--threads", threads, "--json"])
                .output()
                .unwrap();
            assert!(out.status.success(), "{command} {out:?}");
            b.artifacts(&parse(std::str::from_utf8(&out.stdout).unwrap()), paths);
            files.extend(paths.iter().map(|path| fs::read(b.0.join(path)).unwrap()));
        };
        check(
            "hb rc.sp --fund 1meg --probe v(out) --raw-out hb.raw",
            &["hb.raw"],
        );
        check(
            "sp port.sp --start 1meg --stop 1g --points 3 --raw-out sp.raw",
            &["sp.raw"],
        );
        let sens = "sens rc.sp --probe tran(v(out)) --emit-ngspice ex";
        check(
            sens,
            &[
                "ex/01_nominal.sp",
                "ex/02_top1_plus.sp",
                "ex/03_top1_minus.sp",
                "ex/04_top2_plus.sp",
                "ex/manifest.json",
            ],
        );
        check(
            "pdk rc --netlist net.sp --ports a,b --reduce red.dspf",
            &["red.dspf"],
        );
        // A no-clobber failure must not claim the previous files.
        b.artifacts(&b.doc(&sens.split_whitespace().collect::<Vec<_>>(), 6), &[]);
        files
    };
    assert_eq!(publish("1"), publish("4"));
}

#[test]
fn issue_1000_info_and_rc_artifacts_exclude_their_own_report_hash() {
    let b = Case::issue("1000");
    for kind in ["oppoint", "captab"] {
        let doc = b.doc(&["op", "rc.sp", "--info", kind, "-o", "info.json"], 0);
        b.artifacts(&doc, &["info.json"]);
        let saved = parse(&b.read("info.json"));
        assert_eq!(saved["summary"]["info"].string(), kind);
        b.artifacts(&saved, &[]);
    }
    let doc = b.doc(
        &[
            "pdk",
            "rc",
            "--netlist",
            "bus.sp",
            "--ports",
            "in,out",
            "--subckt-out",
            "bus.subckt",
            "--touchstone-out",
            "bus.s2p",
            "-o",
            "cert.json",
        ],
        0,
    );
    for report in [&doc, &parse(&b.read("cert.json"))] {
        b.artifacts(report, &["bus.subckt", "bus.s2p"]);
    }
}

#[test]
fn issue_1000_checkpoint_and_final_flight_record_bytes() {
    let b = Case::new();
    let run = |extra: &[&str]| {
        b.doc(
            &[&["sim", "ok.sp", "--probe", "v(a)"][..], extra].concat(),
            0,
        )
    };
    let saved = run(&[
        "--save-state",
        "state.chk",
        "--save-at",
        "1n",
        "--flight-record",
        "flight.zfr",
    ]);
    b.artifacts(&saved, &["state.chk", "flight.zfr"]);
    let resumed = run(&["--restart", "state.chk", "--flight-record", "resumed.zfr"]);
    b.artifacts(&resumed, &["resumed.zfr"]);
    let swept = run(&["--temp", "20,30", "--flight-record", "sweep.zfr"]);
    b.artifacts(&swept, &["sweep.p0.zfr", "sweep.p1.zfr"]);
}

#[test]
fn issue_1000_interrupted_flight_record_reports_the_flushed_prefix() {
    let b = Case::issue("1000");
    let doc = b.doc(
        &[
            "sim",
            "partial.sp",
            "--probe",
            "v(a)",
            "--flight-record",
            "partial.zfr",
        ],
        4,
    );
    let [trace] = doc["artifacts"].array() else {
        panic!("expected the incomplete trace")
    };
    let path = b.0.join("partial.zfr");
    assert!(matches!(trace["complete"], Json::False));
    assert!(trace["bytes"].number() > 0.);
    assert_eq!(
        trace["bytes"].number(),
        path.metadata().unwrap().len() as f64
    );
    assert_eq!(
        trace["sha256"].string(),
        zams_cli::pdk_install::sha256_file(&path).unwrap()
    );
}

#[test]
fn issue_2072_csv_reports_deck_measurements_on_stderr() {
    let b = Case::new();
    b.write(
        "meas.sp",
        "DC level\nV1 a 0 2\nR1 a 0 1k\n.tran 1n 1n\n.print tran v(a)\n.meas tran vend find v(a) at=1n\n.end",
    );
    let run = |extra: &[&str]| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .args(["meas.sp", "-o", "out.csv"])
            .args(extra)
            .output()
            .unwrap();
        assert!(out.status.success() && out.stdout.is_empty(), "{out:?}");
        String::from_utf8(out.stderr).unwrap()
    };
    let stderr = run(&[]);
    assert_eq!(stderr.matches(".meas vend = 2.00000000e0").count(), 1);
    assert_eq!(b.read("out.csv"), "time_s,v(a)\n0,2\n0.000000001,2\n");
    assert!(!run(&["-o", "out.json"]).contains(".meas"));
    let report = parse(&b.read("out.json"));
    assert_eq!(
        report["runs"].array()[0]["measurements"]["vend"].number(),
        2.
    );
}

#[test]
fn issue_960_control_console_and_warnings_survive_machine_output() {
    let b = Case::issue("0960");
    let console = "ratio = 5.0000000000000000e-1\nhello\n";
    assert!(b.run(&["ratio.cir"], 0).starts_with(console));
    let doc = b.doc(&["ratio.cir"], 0);
    let batch = b.doc(&["-b", "ratio.cir"], 0);
    assert!(b.run(&["ratio.cir", "-o", "out.json"], 0).is_empty());
    for report in [&doc, &batch, &parse(&b.read("out.json"))] {
        assert_eq!(report["summary"]["console"].string(), console);
        let [warning] = report["diagnostics"].array() else {
            panic!("expected one unknown vector warning")
        };
        assert_eq!(warning["severity"].string(), "warning");
        assert!(warning["message"]
            .string()
            .contains("unknown vector v(nope)"));
    }
    let csv = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .args(["ratio.cir", "-o", "out.csv"])
        .output()
        .unwrap();
    assert!(csv.status.success() && csv.stdout.is_empty());
    assert!(String::from_utf8_lossy(&csv.stderr).contains(console));
    assert_eq!(b.read("out.csv"), "v(a),v(b),i(v1)\n1,0.5,-0.0005\n");

    b.write(
        "redirect.cir",
        &b.read("ratio.cir")
            .replace("echo hello", "echo hello > greeting"),
    );
    let doc = b.doc(&["redirect.cir", "-o", "both.csv", "-o", "both.json"], 0);
    assert_eq!(b.read("greeting"), "hello\n");
    for report in [&doc, &parse(&b.read("both.json"))] {
        assert_eq!(
            report["summary"]["console"].string(),
            "ratio = 5.0000000000000000e-1\n"
        );
    }
}

#[test]
fn issue_1249_signed_peak_has_consistent_bounds_and_margin() {
    let b = Case::issue("1249");
    let deck = b.read("abs.sp");
    b.write("advisory.sp", &deck.replace(".assert", ".soa"));
    for args in [
        &["abs.sp"][..],
        &["advisory.sp"],
        &["sim", "abs.sp", "--probe", "v(a)"],
        &["sim", "--soa", "--netlist", "abs.sp"],
        &[
            "mc",
            "abs.sp",
            "--analysis",
            "tran",
            "--runs",
            "2",
            "--probe",
            "v(a)",
        ],
    ] {
        let binding = args[0] != "advisory.sp";
        let doc = b.doc(args, i32::from(binding));
        let checks = doc["checks"].array();
        assert_eq!(checks.len(), if args[0] == "mc" { 2 } else { 1 });
        for check in checks {
            assert_eq!(matches!(check["binding"], Json::True), binding);
            assert_eq!(check["status"].string(), "FAIL");
            assert_eq!(check["value"].number(), -0.0005);
            assert_eq!(check["min"].number(), -0.0001);
            assert_eq!(check["max"].number(), 0.0001);
            assert!((check["margin"].number() + 0.0004).abs() < 1e-15);
        }
    }
    for (limit, exit, margin, absent) in [
        ("i(V1) max=0.1m", 0, 0.0001, Some("min")),
        ("i(V1) min=-0.1m", 1, -0.0004, Some("max")),
        ("v(a) 2", 0, 1., None),
        ("v(a) 1", 0, 0., None),
    ] {
        b.write("other.sp", &deck.replace("i(V1) 0.1m", limit));
        let doc = b.doc(&["other.sp"], exit);
        let check = &doc["checks"].array()[0];
        assert!((check["margin"].number() - margin).abs() < 1e-15);
        if let Some(key) = absent {
            assert!(matches!(check[key], Json::Null));
        }
    }
}

#[test]
fn issue_1356_nested_dc_json_matches_csv_for_every_coordinate() {
    let b = Case::issue("1356");
    b.run(&["n.sp", "-o", "n.csv", "-o", "n.json"], 0);
    let csv = b.read("n.csv");
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("outer_value,inner_value,v(out)"));
    let rows = lines
        .map(|line| parse(&format!("[{line}]")))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 9);
    for doc in [
        parse(&b.read("n.json")),
        b.doc(&["n.sp"], 0),
        b.doc(&["dc", "n.sp"], 0),
    ] {
        let table = &doc["runs"].array()[0]["table"];
        let columns = table["columns"]
            .array()
            .iter()
            .map(|c| c["name"].string())
            .collect::<Vec<_>>();
        assert_eq!(columns, ["outer_value", "inner_value", "v(out)"]);
        assert_eq!(table["rows"].array().len(), rows.len());
        for (row, expected) in table["rows"].array().iter().zip(&rows) {
            for i in 0..3 {
                assert_eq!(row.at(i), expected.at(i));
            }
        }
    }
}

#[test]
fn issue_1229_only_parameters_can_step_charge_and_flux_laws() {
    let b = Case::new();
    for (device, law, values, second) in [
        ("C1", "R1 a y 1k\nC1 y 0 Q='1n*x'", "1n 4n", 0.2212),
        (
            "L1",
            "L1 a y flux='100u*x'\nR1 y 0 100",
            "100u 200u",
            0.3935,
        ),
    ] {
        let deck = format!(
            "* step law\nV1 a 0 PULSE(0 1 0 1n 1n 1 2)\n{law}
.step {device} list {values}
.tran 10n 2u
.meas tran v1 FIND v(y) AT=1u
.end"
        );
        b.write("step.sp", &deck);
        let error = b.doc(&["step.sp"], 3);
        assert!(error["diagnostics"].array()[0]["message"]
            .string()
            .contains("cannot .step"));
        b.doc(&["compat", "step.sp"], 3);
        let nominal = values.split_whitespace().next().unwrap();
        b.write(
            "step.sp",
            &deck.replace(&format!("{nominal}*x"), "{k}*x").replace(
                &format!(".step {device}"),
                &format!(".param k={nominal}\n.step param k"),
            ),
        );
        let doc = b.doc(&["step.sp"], 0);
        let runs = doc["runs"].array();
        assert_eq!(runs.len(), 2);
        for (run, target) in runs.iter().zip([0.6321, second]) {
            assert!((run["measurements"]["v1"].number() - target).abs() < 0.001);
        }
    }
}

#[test]
fn issue_1317_alter_limits_are_additive() {
    let b = Case::new();
    for (base, change, exit) in [
        (".assert v(out) 0.6", ".assert v(in) 5", 1),
        (".assert v(out) max=0.6", ".assert v(out) min=-1", 1),
        (".biaschk v(out) 0.6", ".biaschk v(in) 5", 1),
        (".soa v(out) 0.6", ".soa v(in) 5", 0),
    ] {
        b.write(
            "limits.sp",
            &format!(
                "* limits
.param r=1k
V1 in 0 1
R1 in out {{r}}
R2 out 0 1k
{base}
.tran 1n 2n
.alter case2
.param r=100
{change}
.end"
            ),
        );
        let doc = b.doc(&["limits.sp"], exit);
        let checks = doc["checks"].array();
        assert_eq!(checks.len(), 3, "{doc:?}");
        assert!(
            checks.iter().any(|c| c["point"].number() == 1.
                && c["name"].string() == "v(out)"
                && c["value"].number() > 0.9),
            "{doc:?}"
        );
    }
}

#[cfg(unix)]
#[test]
fn issue_1278_flight_creation_is_an_output_error() {
    use std::os::unix::fs::PermissionsExt;
    let b = Case::new();
    b.write("trace.zfr", "existing");
    let path = b.0.join("trace.zfr");
    fs::set_permissions(&path, fs::Permissions::from_mode(0o444)).unwrap();
    // Privileged test users can still write this file.
    if fs::OpenOptions::new().write(true).open(path).is_err() {
        let doc = b.doc(
            &[
                "sim",
                "ok.sp",
                "--probe",
                "v(a)",
                "--flight-record",
                "trace.zfr",
            ],
            6,
        );
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "OUTPUT");
        assert_eq!(b.read("trace.zfr"), "existing");
    }
}

#[cfg(unix)]
#[test]
fn issue_1278_failed_checkpoint_and_large_raw_writes_preserve_previous_output() {
    let b = Case::new();
    // Exceed the RAW writer's 128 KiB buffer in both analyses.
    b.write(
        "ac.sp",
        "* ac\nV1 a 0 AC 1\nR1 a 0 1k\n.ac dec 1000 1 1e9\n.end",
    );
    b.write("dc.sp", "* dc\nV1 a 0 1\nR1 a 0 1k\n.dc V1 0 9 0.001\n.end");
    for (cmd, input, flag, file) in [
        ("sim", "ok.sp", "--save-state", "state.ck"),
        ("ac", "ac.sp", "-o", "ac.raw"),
        ("dc", "dc.sp", "-o", "dc.raw"),
    ] {
        b.write(file, "existing");
        let out = Command::new("sh")
            .current_dir(&b.0)
            .args(["-c", r#"trap "" XFSZ && ulimit -f 0 && exec "$@""#, "sh"])
            .arg(env!("CARGO_BIN_EXE_zams"))
            .args([cmd, input, "--probe", "v(a)", flag, file, "--json"])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(6), "{cmd}: {out:?}");
        let doc = parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(doc["exit_code"].number(), 6.);
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "OUTPUT");
        assert_eq!(b.read(file), "existing");
    }
}

#[test]
fn issue_1763_behavioral_current_servo_uses_forward_transport() {
    let b = Case::new();
    b.write(
        "servo.sp",
        "B-source servo
Vce rail 0 3
Vs rail c 0
B1 0 b I=-1000*i(Vs)
Ic 0 c 1m
Q1 c b 0 q
.model q npn(is=1e-16 bf=100)
.op
.end",
    );
    let op = b.doc(&["op", "servo.sp"], 0);
    let table = &op["runs"].array()[0]["table"];
    let base = table["columns"]
        .array()
        .iter()
        .position(|c| c["name"].string() == "v(b)")
        .unwrap();
    assert!((table["rows"].array()[0].at(base) - 0.7742302443).abs() < 1e-7);
    let why = b.doc(&["why", "convergence", "servo.sp"], 0);
    let retry = why["summary"]["recovery"].array().last().unwrap();
    assert_eq!(retry["stage"].string(), "bjt_feedback");
    assert_eq!(retry["outcome"].string(), "converged");
}

#[test]
fn issue_1775_oscillator_and_pll_enforce_transient_limits() {
    let b = Case::new();
    let vco = include_str!("../v0300/vc30.sp");
    b.write("vc30.sp", &vco.replace(".end", ".assert v(out) 0.1\n.end"));
    b.write("pll.json", include_str!("../v0300/plla.json"));
    b.write(
        "pllf.sp",
        &include_str!("../v0300/pllf.sp")
            .replace("dc 0", "dc 1m")
            .replace(".end", ".assert v(ctrl) 0.5\n.tran 1n 5n\n.end"),
    );
    b.write(
        "pllp.sp",
        &include_str!("../v0300/pllp.sp").replace(".end", ".assert v(out) min=0.1\n.end"),
    );
    for (args, peaks) in [
        (
            &["osc", "vc30.sp", "--sens", "C1", "--probe", "v(out)"][..],
            &[1.][..],
        ),
        (&["rf", "--pll-noise", "pll.json"][..], &[1., 0., 1.][..]),
    ] {
        let doc = b.doc(args, 1);
        let mut checks = doc["checks"]
            .array()
            .iter()
            .filter(|c| c["kind"].string() == "assert");
        for (point, peak) in peaks.iter().enumerate() {
            let check = checks.next().unwrap();
            assert_eq!(check["point"].number(), point as f64);
            assert_eq!(check["status"].string(), "FAIL");
            assert!((check["value"].number().abs() - peak).abs() < 1e-3);
        }
        assert!(checks.next().is_none());
    }

    // The nominal deck and the first bias pass. Only the second bias fails.
    b.write(
        "vc30.sp",
        &vco.replace(".end", ".biaschk v(tune) 0.05\n.end"),
    );
    let study = [
        "study",
        "pss",
        "--corner",
        "TT=vc30.sp",
        "--probe",
        "v(out)",
        "--vctrl",
        "0.04,0.1",
    ];
    let trim = [
        "--engine",
        "hb",
        "--trim",
        "vcxo",
        "--fund",
        "50meg",
        "--harmonics",
        "7",
    ];
    for extra in [&[][..], &trim[..]] {
        let doc = b.doc(&[&study[..], extra].concat(), 1);
        let message = doc["diagnostics"].array()[0]["message"].string();
        assert!(
            message.contains("Vctrl=0.1") && message.contains(".assert"),
            "{message}"
        );
    }
}

#[test]
fn issue_1775_swcap_and_pod_check_the_input_waveform() {
    let b = Case::new();
    for (args, devices) in [
        (
            &["swcap", "rc.sp"][..],
            "S1 out 0 in 0 sw\n.model sw sw vt=0.5 vh=0.1 ron=10k roff=1meg",
        ),
        (
            &["pdk", "rc", "rc.sp", "--method", "pod-deim", "--order", "2"][..],
            "D1 out b dm\nR2 b 0 10k\nC2 b 0 100p\n.model dm d is=1e-14",
        ),
    ] {
        for (limit, exit) in [(0.5, 1), (1.1, 0)] {
            b.write("rc.sp", &format!(
                "ramp\nV1 in 0 PWL(0 0 1u 1)\nR1 in out 1k\nC1 out 0 100p\n{devices}\n.assert v(in) {limit}\n.tran 5n 1u\n.end"
            ));
            let doc = b.doc(args, exit);
            let mut checks = doc["checks"]
                .array()
                .iter()
                .filter(|c| c["kind"].string() == "assert");
            let check = checks.next().unwrap();
            assert!(checks.next().is_none());
            assert_eq!(check["point"].number(), 0.);
            assert!((check["value"].number() - 1.).abs() < 1e-9);
            assert_eq!(
                check["status"].string(),
                if exit == 1 { "FAIL" } else { "PASS" }
            );
        }
    }
    // Failure to initialize the assertion transient is an execution error.
    b.write(
        "singular.sp",
        "conflict\nV1 in 0 1\nV2 in 0 2\n.assert v(in) 3\n.tran 1n 5n\n.end",
    );
    let doc = b.doc(&["swcap", "singular.sp"], 4);
    assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "EXECUTION");
}
