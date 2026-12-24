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
        assert_eq!(j["schema"].string(), "zams.result/2");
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
        let comparable = out.replace(&format!("\"threads\":{n}"), "");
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
    ] {
        let j = b.doc(&cmd.split_whitespace().collect::<Vec<_>>(), 2);
        assert!(j["diagnostics"].array()[0]["message"]
            .string()
            .contains("Use zams"));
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
        "tran",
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
    let j = b.doc(&[COSIM, &["--incremental", "-o", "hit.xwf2"]].concat(), 1);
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
                "x.xwf2",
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
    for path in ["x.fst", "x.xwf2"] {
        assert!(b.0.join(path).metadata().unwrap().len() > 100);
    }
    b.doc(&["wave", "summary", "x.xwf2"], 0);
}
#[test]
fn peer_death_flushes_prefix() {
    let b = timing(false, "");
    b.write(
        "dut.sv",
        &SV.replace("endmodule", "initial #55 $finish; endmodule"),
    );
    let j = b.doc(
        &[COSIM, &["-o", "prefix.xwf2", "-o", "prefix.events"]].concat(),
        4,
    );
    assert!(matches!(j["artifacts"].array()[0]["complete"], Json::False));
    assert!(b.doc(&["wave", "summary", "prefix.xwf2"], 0)["summary"]["points"].number() > 1.);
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
    assert_eq!(count, 23);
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
            assert_eq!(j["schema"].string(), "zams.result/2");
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
        for alias in [["--json-out", "-"], ["--format", "json"]] {
            let j = parse(&b.run(&[args, &alias].concat(), 0));
            assert_eq!(j["schema"].string(), "zams.result/2");
        }
    }
    for output in [&[][..], &["--out", "export.csv"]] {
        let j = b.doc(
            &[
                &["wave", "export", "out.zwf", "--format", "csv"][..],
                output,
            ]
            .concat(),
            0,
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
        assert_eq!(doc["schema"].string(), "zams.result/2");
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
