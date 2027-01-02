//! Exercise the real deck planner, PVT expansion and campaign readers.

use crate::{json, test_dir};
use std::{fs, path::PathBuf, process::Command};

const DIVIDER: &str = "* divider
.param supply=1 load=1k
V1 in 0 {supply} AC 1
R1 in out 1k
R2 out 0 {load}
.save v(out)
";

struct Case(PathBuf);

impl Case {
    fn new() -> Self {
        Self(test_dir::create("batch-plan"))
    }

    fn write(&self, file: &str, body: &str) {
        fs::write(self.0.join(file), body).unwrap();
    }

    fn deck(&self, cards: &str) {
        self.write("test.sp", &format!("{DIVIDER}{cards}\n.end\n"));
    }

    fn read(&self, file: &str) -> String {
        fs::read_to_string(self.0.join(file)).unwrap()
    }

    fn run(&self, args: &[&str], code: i32) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .arg("--json")
            .output()
            .unwrap();
        let stdout = String::from_utf8(out.stdout).unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(
            out.status.code(),
            Some(code),
            "{args:?}: {stderr}\n{stdout}"
        );
        assert!(
            !stderr.contains("panicked") && !stdout.contains("\"INTERNAL\""),
            "{stderr}\n{stdout}"
        );
        assert_eq!(stdout.lines().count(), 1);
        let doc = json::parse(&stdout);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(doc["exit_code"].number(), f64::from(code));
        if code != 0 {
            assert_eq!(doc["status"].string(), "ERROR");
            assert!(doc["runs"].array().is_empty(), "{stdout}");
            assert!(doc["artifacts"].array().is_empty(), "{stdout}");
        }
        stdout
    }

    // Check each attestation against this invocation's files before comparing
    // the rest of result/3 byte for byte. Paths vary by destination and a live
    // parallel ledger appends chunks in completion order. Canonical merges
    // still have to reproduce the serial files themselves below.
    fn campaign_result(&self, dir: &str, stdout: impl AsRef<[u8]>) -> String {
        let text = std::str::from_utf8(stdout.as_ref()).unwrap();
        let doc = json::parse(text);
        let entries = doc["artifacts"].array();
        let files = ["campaign.json", "trials.zlg", "report.csv", "report.json"];
        assert_eq!(entries.len(), files.len());
        for (entry, file) in entries.iter().zip(files) {
            let relative = std::path::Path::new(dir).join(file);
            assert_eq!(std::path::Path::new(entry["path"].string()), relative);
            let path = self.0.join(relative);
            assert_eq!(entry["format"].string(), path.extension().unwrap());
            assert_eq!(
                entry["bytes"].number(),
                path.metadata().unwrap().len() as f64
            );
            assert_eq!(
                entry["sha256"].string(),
                zams_cli::pdk_install::sha256_file(&path).unwrap()
            );
            assert!(matches!(entry["complete"], json::Json::True));
        }
        let (body, artifacts) = text.rsplit_once(r#""artifacts":["#).unwrap();
        let (_, tail) = artifacts.split_once(']').unwrap();
        format!(r#"{body}"artifacts":[]{tail}"#)
    }

    fn reject(&self, args: &[&str], code: i32, reason: &str) {
        let text = self.run(args, code);
        assert!(
            json::parse(&text)["diagnostics"]
                .array()
                .iter()
                .any(
                    |d| d["severity"].string() == "error" && d["message"].string().contains(reason)
                ),
            "{args:?}: expected {reason:?} in {text}"
        );
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

// The contract records the requested worker count. Compare all other bytes,
// including summary, run order, full-precision samples and artifact digests.
fn same_report(one: &str, four: &str) {
    assert_eq!(json::parse(one)["provenance"]["threads"].number(), 1.);
    assert_eq!(json::parse(four)["provenance"]["threads"].number(), 4.);
    assert_eq!(one, crate::wave_a::result::serial_provenance(four));
}

#[test]
fn issue_1582_batch_and_compat_locate_unscheduled_cell_analyses() {
    let c = Case::new();
    let reject = |file: &str, line: usize| {
        let site = format!("{file}:{line}:");
        c.reject(&[file], 3, &site);
        let audit = json::parse(&c.run(&["compat", file], 3));
        assert_eq!(audit["summary"]["silent_ignores"].number(), 0.);
        assert!(audit["summary"]["cards"].array().iter().any(|card| {
            card["status"].string() == "unsupported"
                && card["diagnostic"].string().contains(&site)
                && card["diagnostic"].string().contains("top level")
        }));
    };
    for (card, top) in [
        (".ac dec 2 1k 1meg", ""),
        (".dc Vlocal 0 1 0.1", ""),
        (".tran 10n 2u", ""),
        (".noise v(b) Vlocal dec 2 1k 1meg", ""),
        (".four 1meg v(b)", ".tran 10n 2u"),
    ] {
        c.write(
            "cell.sp",
            &format!(
                "cell analysis
V1 in 0 dc 1 ac 1
X1 in out c
.subckt c a b
Vlocal a drive dc 0 ac 1
R1 drive b 1k
C1 b 0 1n
{card}
.ends
{top}
.end"
            ),
        );
        reject("cell.sp", 8);
    }
    c.write(
        "cell.scs",
        "simulator lang=spectre
subckt c (a b)
R1 (a b) resistor r=1k
C1 (b 0) capacitor c=1n
xf1 (b 0) xf start=1k stop=1M dec=2
ends c
V1 (in 0) vsource dc=1 mag=1
X1 (in out) c
op0 dc",
    );
    reject("cell.scs", 5);
}

#[test]
fn malformed_overrides_and_degenerate_grids_fail_before_scheduling() {
    let c = Case::new();
    c.deck(".op");
    for (flag, value) in [
        ("--set", "=1"),
        ("--set", "supply="),
        ("--set", "supply=1,,2"),
        ("--set", "supply=1,NaN"),
        ("--set", "load=-Inf"),
        ("--set", "load=1e309"),
        ("--temp", "20,"),
        ("--temp", "NaN"),
        ("--temp", "+Inf"),
        ("--temp", "-273.15"),
        ("--temp", "-300"),
    ] {
        c.reject(&["test.sp", flag, value], 3, flag);
    }
    c.reject(
        &["test.sp", "--set", "supply=1", "--set", " SUPPLY =2"],
        3,
        "duplicate --set",
    );
    for (cards, message) in [
        (".step param supply list\n.op", "empty LIST"),
        (".temp\n.op", "empty list"),
        (".step param load 2 2 -0\n.op", "nonzero increment"),
        (".step param load 1 2 -1\n.op", "empty range"),
        (".step dec param load 0 2 3\n.op", "START must be positive"),
        (
            ".step param load list 1 2\n.step param LOAD list 2 3\n.op",
            "duplicate sweep axis",
        ),
        (
            ".temp 0 27\n.step temp list 1 2\n.op",
            "duplicate sweep axis",
        ),
        (".dc sweep monte=0", "monte=N"),
        (".dc sweep monte=3 MONTE=4", "duplicate monte"),
        (
            ".dc V1 0 2 1\n.alter changed\n.dc sweep monte=2",
            "Monte Carlo analysis",
        ),
        (
            ".dc temp 30 40 10 temp 30 40 10",
            "duplicate .dc temperature",
        ),
        (
            ".dc temp 20 40 20\n.alter changed\n.dc temp list",
            "empty LIST",
        ),
        (".temp 0 27\n.dc sweep monte=500001", "point limit"),
        (
            ".step param load 1 1001 1\n.step param supply 1 1000 1\n.op",
            "point limit",
        ),
    ] {
        c.deck(cards);
        c.reject(&["test.sp"], 3, message);
    }
}

#[test]
fn bounded_parameters_reject_nonfinite_reversed_and_unrepresentable_spans() {
    let c = Case::new();
    for (bounds, reason) in [
        ("NaN,0,1", "non-finite"),
        ("1,-inf,2", "non-finite"),
        ("1,0,1e309", "non-finite"),
        ("1,1,1", "bisection bounds"),
        ("2,3,1", "bisection bounds"),
        ("3,0,2", "bisection bounds"),
        ("0,-1e308,1e308", "bisection bounds"),
    ] {
        c.write(
            "test.sp",
            &format!(
                "* search
.param x=opt1({bounds})
.model search opt method=bisection
V1 out 0 {{x}}
R1 out 0 1k
.tran 1n 3n sweep optimize=opt1 results=y model=search
.meas tran y find v(out) at=2n goal=0.8
.end\n"
            ),
        );
        c.reject(&["test.sp"], 3, reason);
    }
}

#[test]
fn corners_require_distinct_safe_names_files_and_a_bounded_product() {
    let c = Case::new();
    c.deck(".tran 1n 2n");
    c.reject(&["study", "sim"], 2, "at least one --corner");
    for spec in [
        "tt",
        "=test.sp",
        "tt=",
        ".=test.sp",
        "..=test.sp",
        "../ss=test.sp",
        "a\\b=test.sp",
        "tt=test.sp",
    ] {
        c.reject(
            &["study", "sim", "--corner", "tt=test.sp", "--corner", spec],
            2,
            "corner",
        );
    }
    let study = [
        "study",
        "sim",
        "--corner",
        "a=test.sp",
        "--corner",
        "b=test.sp",
    ];
    for (flag, value, reason) in [
        ("--temp", "20,-300", "absolute zero"),
        ("--set", "load=1,NaN", "non-finite"),
        ("--set", "load=1,,2", "invalid scalar"),
        ("--raw-out", "shared.raw", "duplicate PVT output"),
    ] {
        c.reject(&[&study[..], &[flag, value]].concat(), 2, reason);
    }
    assert!(!c.0.join("shared.raw").exists());
    let values = "1,".repeat(999) + "1";
    c.reject(
        &[
            &study[..],
            &["--temp", &values, "--set", &format!("supply={values}")],
        ]
        .concat(),
        2,
        "PVT sweep",
    );
}

#[test]
fn parallel_study_sim_keeps_supplied_corner_order_and_all_measurements() {
    let c = Case::new();
    let corners = ["ss", "tt", "ff"];
    for (name, load) in corners.iter().zip(["3k", "1k", "0.5k"]) {
        let body = DIVIDER.replace("load=1k", &format!("load={load}"));
        c.write(
            &format!("{name}.sp"),
            &format!("{body}.tran 1n 3n\n.meas tran value find v(out) at=2n\n.end\n"),
        );
    }
    let run = |n| {
        c.run(
            &[
                "study",
                "sim",
                "--corner",
                "ss={corner}.sp",
                "--corner",
                "tt={corner}.sp",
                "--corner",
                "ff={corner}.sp",
                "--temp",
                "27,-40",
                "--set",
                "supply=1.2,0.8",
                "--jobs",
                n,
                "--threads",
                n,
            ],
            0,
        )
    };
    let one = run("1");
    same_report(&one, &run("4"));
    let doc = json::parse(&one);
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 12);
    for (i, r) in runs.iter().enumerate() {
        assert_eq!(r["corner"].string(), corners[i / 4]);
        assert_eq!(r["coordinates"]["temp"].number(), [27., -40.][i / 2 % 2]);
        let supply = [1.2, 0.8][i % 2];
        assert_eq!(r["coordinates"]["supply"].number(), supply);
        let expected = supply * [0.75, 0.5, 1. / 3.][i / 4];
        assert!((r["measurements"]["value"].number() - expected).abs() < 1e-14);
    }
}

#[test]
fn malformed_pvt_manifests_fail_before_opening_recordings() {
    let c = Case::new();
    for corners in [
        "[]",
        r#"[{"name":" ","a":"a","b":"b"}]"#,
        r#"[{"name":"tt","a":"a","b":"b"},{"name":"tt","a":"c","b":"d"}]"#,
        r#"[{"name":"tt","a":"a","b":"b","voltage_v":1e309}]"#,
        r#"[{"name":"tt","a":"a","b":"b","temp_c":"NaN"}]"#,
        r#"[{"name":"tt","a":"a","b":"b","unknown":0}]"#,
    ] {
        c.write("pvt.json", &format!(r#"{{"corners":{corners}}}"#));
        let text = c.run(
            &[
                "study",
                "equiv",
                "--pvt",
                "pvt.json",
                "--epsilon-v",
                "1m",
                "--delta-t",
                "10p",
                "--glitch-min-width",
                "20p",
                "--glitch-min-amp",
                "5m",
            ],
            3,
        );
        assert_eq!(
            json::parse(&text)["summary"]["study_equiv"]["reason_code"].string(),
            "TUBE_USAGE_INVALID"
        );
    }
}

#[test]
fn manifests_reject_bad_schema_types_duplicate_fields_and_invalid_limits() {
    let c = Case::new();
    c.deck(".op");
    for (text, reason) in [
        (r#"{"schema_version":2,"cases":["#, "expected"),
        (r#"{"cases":[]}"#, "missing manifest schema_version"),
        (r#"{"schema_version":1,"cases":[]}"#, "migrate"),
        (r#"{"schema_version":"2","cases":[]}"#, "unsupported"),
        (r#"{"schema_version":2,"schema_version":2}"#, "duplicate"),
        (r#"{"schema_version":2,"cases":[]}"#, "nonempty"),
        (
            r#"{"schema_version":2,"cases":[{"name":"a","netlist":"test.sp"}]}{}"#,
            "one manifest",
        ),
        (
            r#"{"schema_version":2,"cases":[{"name":"a","netlist":"test.sp","typo":1}]}"#,
            "unknown",
        ),
        (
            r#"{"schema_version":2,"cases":[{"name":"a","netlist":"test.sp"},{"name":"a","netlist":"test.sp"}]}"#,
            "duplicate case",
        ),
        (
            r#"{"schema_version":2,"cases":[{"name":"a","netlist":"test.sp","max_abs_v":1e309}]}"#,
            "finite",
        ),
        (
            r#"{"schema_version":2,"cases":[{"name":"a","netlist":"test.sp","meas":[{"name":"v","min":1,"max":0}]}]}"#,
            "bounds",
        ),
    ] {
        c.write("bad.json", text);
        c.reject(&["check", "--manifest", "bad.json"], 3, reason);
    }
}

#[test]
fn invalid_campaign_manifest_cannot_create_a_ledger() {
    let c = Case::new();
    c.deck(".op");
    c.write("ss.inc", ".param load=1k\n");
    let plan = r#"{"schema":"zams.study/1","seed":1,"runs":2,"dut":"xdut",
        "tests":[{"name":"bias","analysis":"dc","netlist":"test.sp","capture":["v(out)"]}]}"#;
    let reject = |body: &str, reason: &str| {
        c.write("plan.json", body);
        c.reject(
            &["study", "run", "plan.json", "--out", "results"],
            3,
            reason,
        );
        assert!(!c.0.join("results").exists());
    };
    reject(&plan.replace("study/1", "study/2"), "invalid zams.study/1");
    for (count, reason) in [("0", "invalid zams.study/1"), ("1000001", "point limit")] {
        reject(
            &plan.replace(r#""runs":2"#, &format!(r#""runs":{count}"#)),
            reason,
        );
    }
    for (field, reason) in [
        (r#""sets":{"load":[]}"#, "invalid set axis"),
        (r#""sets":{"load":1,"LOAD":2}"#, "invalid set axis"),
        (r#""sets":{"load":["-Inf"]}"#, "non-finite"),
        (r#""temps":["NaN"]"#, "non-finite"),
        (r#""temps":[-273.16]"#, "absolute zero"),
        (
            r#""corners":["../ss=ss.inc"]"#,
            "invalid or duplicate corner",
        ),
        (r#""corners":["ss=ss.inc","ss=ss.inc"]"#, "duplicate corner"),
        (
            r#""corners":[{"name":"ok","file":"ss.inc","typo":1}]"#,
            "unknown corner field",
        ),
        (r#""specs":[{"min":2,"max":1}]"#, "invalid spec limits"),
    ] {
        reject(&plan.replacen('{', &format!("{{{field},"), 1), reason);
    }
}

#[test]
fn batch_keeps_cartesian_order_and_all_bytes_across_worker_counts() {
    let c = Case::new();
    c.deck("C1 out 0 1n\n.op\n.ac lin 25 100 100k");
    let run = |n| {
        let doc = c.run(
            &[
                "-b",
                "test.sp",
                "--set",
                "supply=2,1",
                "--set",
                "load=3k,1k",
                "--temp",
                "125,-40",
                "--threads",
                n,
                "-o",
                "all.csv",
                "-o",
                "all.raw",
                "-o",
                "all.json",
            ],
            0,
        );
        (
            doc,
            c.read("all.json"),
            c.read("all.csv"),
            fs::read(c.0.join("all.raw")).unwrap(),
        )
    };
    let one = run("1");
    let four = run("4");
    same_report(&one.0, &four.0);
    same_report(&one.1, &four.1);
    assert_eq!(one.2, four.2);
    assert_eq!(one.3, four.3);
    assert_eq!(one.2.lines().count(), 1 + 8 * 26);
    assert_eq!(one.3.windows(6).filter(|s| *s == b"Title:").count(), 16);
    let doc = json::parse(&one.1);
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 16);
    for (i, run) in runs.iter().enumerate() {
        let coords = &run["coordinates"];
        assert_eq!(run["index"].number(), i as f64);
        assert_eq!(coords["temp"].number(), [125., -40.][i / 4 % 2]);
        let supply = [2., 1.][i / 2 % 2];
        let load = [3000., 1000.][i % 2];
        assert_eq!(coords["supply"].number(), supply);
        assert_eq!(coords["load"].number(), load);
        let rows = run["table"]["rows"].array();
        if i < 8 {
            assert_eq!(run["analysis"].string(), "op");
            assert!((rows[0].at(0) - supply * load / (1000. + load)).abs() < 1e-14);
        } else {
            assert_eq!(run["analysis"].string(), "ac");
            assert_eq!(rows.len(), 25);
            assert_eq!(rows[0].at(0), 100.);
            assert_eq!(rows[24].at(0), 100_000.);
        }
    }
}

#[test]
fn campaign_orders_process_voltage_temperature_and_reduces_all_trials() {
    let c = Case::new();
    c.write("ss.inc", ".param shift=-0.1\n");
    c.write("ff.inc", ".param shift=0.1\n");
    c.write(
        "test.sp",
        "* campaign
.param supply=1 delta=agauss(0,0.01,1)
V1 out 0 {supply+shift+temper/1k+delta}
R1 out 0 1k
.op
.end\n",
    );
    let run = |n, dir| {
        c.run(
            &[
                "study",
                "mc",
                "--netlist",
                "test.sp",
                "--analysis",
                "dc",
                "--probe",
                "v(out)",
                "--corner",
                "ss=ss.inc",
                "--corner",
                "ff=ff.inc",
                "--set",
                "supply=1.2,1",
                "--temp",
                "27,-40",
                "--seed",
                "29",
                "--runs",
                "19",
                "--threads",
                n,
                "--campaign",
                dir,
            ],
            0,
        )
    };
    let one = run("1", "serial");
    let four = run("4", "parallel");
    same_report(
        &c.campaign_result("serial", &one),
        &c.campaign_result("parallel", &four),
    );
    for file in ["report.json", "report.csv", "campaign.json"] {
        assert_eq!(
            c.read(&format!("serial/{file}")),
            c.read(&format!("parallel/{file}"))
        );
    }
    let report = json::parse(&one);
    let summary = &report["summary"];
    assert_eq!(summary["overall"]["trials"].number(), 8. * 19.);
    assert_eq!(summary["points"].array().len(), 8);
    for (i, p) in summary["points"].array().iter().enumerate() {
        assert_eq!(p["point_index"].number(), i as f64);
        assert_eq!(p["corner"].string(), ["ss", "ff"][i / 4]);
        assert_eq!(p["temperature"].number(), [27., -40.][i / 2 % 2]);
        assert_eq!(p["overrides"]["supply"].number(), [1.2, 1.][i % 2]);
        assert_eq!(p["passed"].number(), 19.);
        assert!(p["metrics"].array()[0]["sigma"].number() > 0.);
    }
}

#[test]
fn singleton_range_and_repeated_adjacent_binary64_values_preserve_order() {
    let c = Case::new();
    c.deck(".step param load 1k 1k 10\n.op");
    let text = c.run(
        &[
            "test.sp",
            "--set",
            "supply=1,1.0000000000000002,1",
            "-o",
            "all.csv",
        ],
        0,
    );
    let report = json::parse(&text);
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 3);
    for (r, v) in runs.iter().zip([1., 1.0_f64.next_up(), 1.]) {
        assert_eq!(r["coordinates"]["supply"].number().to_bits(), v.to_bits());
    }
    assert_eq!(
        c.read("all.csv"),
        "load,supply,v(out)\n1000,1,0.5\n1000,1.0000000000000002,0.5000000000000001\n1000,1,0.5\n"
    );
}

#[test]
fn monte_trials_append_from_the_first_corner_and_never_replace_a_user_axis() {
    let c = Case::new();
    c.deck(".step param supply list 2 1\n.dc sweep monte=3");
    let text = c.run(
        &[
            "test.sp",
            "-o",
            "trials.csv",
            "-o",
            "trials.raw",
            "--raw-ascii",
        ],
        0,
    );
    assert_eq!(json::parse(&text)["runs"].array().len(), 6);
    assert_eq!(
        c.read("trials.csv"),
        "monte,supply,v(out)\n0,2,1\n1,2,1\n2,2,1\n0,1,0.5\n1,1,0.5\n2,1,0.5\n"
    );
    let raw = c.read("trials.raw");
    assert_eq!(raw.matches("Title:").count(), 6);
    for i in 0..6 {
        assert!(raw.contains(&format!("Title: Zams run {i} monte={}", i % 3)));
    }
    for cards in [
        ".param monte=1\n.step param MONTE list 1 2\n.dc sweep monte=3",
        ".data cases monte\n4\n5\n.enddata\n.dc data=cases sweep monte=2",
        ".data monte supply\n1\n2\n.enddata\n.dc data=monte sweep monte=2",
    ] {
        c.deck(cards);
        c.reject(&["test.sp"], 3, "monte");
    }
    c.deck(".tran 1n 3n sweep monte=2");
    for file in ["out.vcd", "out.fst"] {
        c.write(file, "previous");
        c.reject(&["test.sp", "-o", file], 3, "one transient trace");
        assert_eq!(c.read(file), "previous");
    }
}

#[test]
fn rebuilt_dc_curves_use_the_matching_draw_and_rebind_measurement_nodes() {
    let c = Case::new();
    c.write(
        "test.sp",
        "* rebuilt
.param supply=agauss(1,0.1,1)
.if (temper < -10)
Vdummy dummy 0 7
.endif
V1 out 0 {supply}
R1 out 0 1k
.save v(out)
.dc sweep monte=3
.dc temp -40 0 20 sweep monte=3
.meas dc read find v(out) at=0
.end\n",
    );
    let result = c.run(&["test.sp"], 0);
    let doc = json::parse(&result);
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 6);
    assert_ne!(
        runs[0]["table"]["rows"].array()[0].at(0),
        runs[1]["table"]["rows"].array()[0].at(0)
    );
    for (op, dc) in runs[..3].iter().zip(&runs[3..]) {
        let expected = op["table"]["rows"].array()[0].at(0);
        let rows = dc["table"]["rows"].array();
        assert_eq!(rows.len(), 3);
        for (row, t) in rows.iter().zip([-40., -20., 0.]) {
            assert_eq!(row.at(0), t);
            assert_eq!(row.at(1), expected);
        }
        assert_eq!(dc["measurements"]["read"].number(), expected);
    }
}

#[test]
fn nested_dc_keeps_the_source_fast_and_checks_every_temperature() {
    let c = Case::new();
    c.deck(".dc V1 0 2 1 temp 30 40 10");
    let run = |n| c.run(&["test.sp", "--threads", n, "-o", "temp.csv"], 0);
    let one = run("1");
    let csv = c.read("temp.csv");
    same_report(&one, &run("4"));
    assert_eq!(csv, c.read("temp.csv"));
    assert_eq!(
        csv,
        "temp,source_value,v(out)\n30,0,0\n30,1,0.5\n30,2,1\n40,0,0\n40,1,0.5\n40,2,1\n"
    );
    c.deck(".dc temp 20 40 20\n.if (temper > 30)\nRbad out 0 {undefined_param}\n.endif");
    let text = c.run(&["compat", "test.sp"], 3);
    assert!(json::parse(&text)["summary"]["cards"]
        .array()
        .iter()
        .any(|card| card["status"].string() == "unsupported"
            && card["diagnostic"].string().contains("undefined_param")));
}

#[test]
fn altered_only_analyses_survive_lowering_and_keep_the_original_ordinal() {
    let c = Case::new();
    c.deck(".alter unused\n.alter mc\n.dc sweep monte=2\n.alter unused");
    let text = c.run(&["test.sp"], 0);
    let doc = json::parse(&text);
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 2);
    for (i, r) in runs.iter().enumerate() {
        assert_eq!(r["coordinates"]["alter"].number(), 2.);
        assert_eq!(r["coordinates"]["monte"].number(), i as f64);
    }
    c.deck(".alter rf\n.pss fund=1e6 harms=2");
    c.reject(&["test.sp"], 3, "nonzero forcing");

    // A leading .alter shares index zero with the implicit OP. It must
    // reach empty-deck validation instead of filtering out the base case.
    c.write("test.sp", "* implicit op\n.alter empty\n.end\n");
    c.reject(&["test.sp"], 3, "no circuit elements");

    c.deck(".alter empty");
    let text = c.run(&["test.sp"], 0);
    let doc = json::parse(&text);
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 2);
    for (i, run) in runs.iter().enumerate() {
        assert_eq!(run["analysis"].string(), "op");
        assert_eq!(run["coordinates"]["alter"].number(), i as f64);
        assert_eq!(run["table"]["rows"].array()[0].at(0), 0.5);
    }
}

#[test]
fn altered_temperatures_replace_the_inner_grid_in_declaration_order() {
    let c = Case::new();
    let cards = ".dc temp 20 30 10\n.alter descending\n.dc temp list 35 25 15\n.alter inherited";
    c.deck(cards);
    let text = c.run(&["test.sp", "--set", "supply=1,2"], 0);
    c.deck(&format!(".temp -40 125\n{cards}"));
    assert_eq!(text, c.run(&["test.sp", "--set", "supply=1,2"], 0));
    let report = json::parse(&text);
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 6);
    for (i, r) in runs.iter().enumerate() {
        let axis = r["table"]["rows"]
            .array()
            .iter()
            .map(|row| row.at(0))
            .collect::<Vec<_>>();
        assert_eq!(r["coordinates"]["alter"].number(), (i / 2) as f64);
        if i / 2 == 1 {
            assert_eq!(axis, [35., 25., 15.]);
        } else {
            assert_eq!(axis, [20., 30.]);
        }
    }
}

#[test]
fn error_reports_cannot_overwrite_includes_or_escape_control_paths() {
    let c = Case::new();
    let input = ".param supply=1\n";
    c.write("part.json", input);
    fs::create_dir(c.0.join("sub")).unwrap();
    for (body, reason) in [
        (".meas tran m find v(out) at=1n\n.op", "matching analysis"),
        (
            ".op\n.control\nrun\nwrite ../escape.raw\n.endc",
            "parent traversal",
        ),
    ] {
        c.write(
            "test.sp",
            &format!("* inputs\n.include part.json\nV1 out 0 {{supply}}\n{body}\n.end\n"),
        );
        c.reject(&["test.sp", "-o", "sub/../part.json"], 3, reason);
        assert_eq!(c.read("part.json"), input);
    }
    c.write(
        "test.sp",
        "* inputs\n.include part.json\nV1 out 0 {supply}\n.op\n.end\n",
    );
    c.write("error.json", "stale");
    c.reject(
        &[
            "test.sp",
            "--threads",
            "0",
            "-o",
            "part.json",
            "-o",
            "error.json",
        ],
        2,
        "threads",
    );
    assert_eq!(c.read("part.json"), input);
    assert_eq!(json::parse(&c.read("error.json"))["exit_code"].number(), 2.);
    for include in [".include part.json", ".if en\n.include part.json\n.endif"] {
        c.write(
            "test.sp",
            &format!("* inputs\n.param en=1\n{include}\nV1 out 0 {{supply}}\n.op\n.end\n"),
        );
        for flag in ["--set", "--temp"] {
            c.write("error.json", "stale");
            let args = ["test.sp", flag, "broken", "-opart.json", "-oerror.json"];
            c.reject(&args, 3, flag);
            assert_eq!(c.read("part.json"), input);
            assert_eq!(json::parse(&c.read("error.json"))["exit_code"].number(), 3.);
        }
    }
    c.deck(".op");
    c.reject(
        &["test.sp", "-o", "a.csv", "-o", "sub/../a.csv"],
        2,
        "duplicate output",
    );
    assert!(!c.0.join("a.csv").exists());
}

#[test]
fn monte_and_study_replay_the_mc_noise_stream_for_each_trial() {
    let c = Case::new();
    let deck = "thermal noise
Xdut out cell
.subckt cell a
R1 a 0 1k
.ends
.tran 1n 20n
.trannoise fmax=500meg seed=3
.meas tran v find v(out) at=20n
.end";
    c.write("study.json", r#"{"schema":"zams.study/1","seed":7,"runs":192,"variation":"all","dut":"xdut","corners":[],"temps":[27],"sets":{},
 "tests":[{"name":"t","netlist":"noise.sp","analysis":"tran","capture":["v(out)"],"calc":[]}],
 "specs":[{"name":"s","test":"t","calc":"v(out)","min":-50e-6,"max":50e-6}]}"#);
    let command = |args: &[&str], code| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&c.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    for seed in ["", " seed=3"] {
        let body = deck.replace(" seed=3", seed);
        c.write("noise.sp", &body);
        c.write(
            "monte.sp",
            &body.replace(".tran 1n 20n", ".tran 1n 20n sweep monte=192"),
        );
        let batch_report = |threads| {
            c.run(&["monte.sp", "--threads", threads, "-o", "full.json"], 0);
            c.read("full.json")
        };
        let one = batch_report("1");
        same_report(&one, &batch_report("4"));
        let mc = command(
            &["mc", "noise.sp", "--analysis", "tran", "--runs", "192"],
            0,
        );
        let reference: Vec<_> = mc
            .lines()
            .skip(1)
            .map(|row| row.rsplit(',').next().unwrap().parse::<f64>().unwrap())
            .collect();
        let batch: Vec<_> = json::parse(&one)["runs"]
            .array()
            .iter()
            .map(|run| run["metrics"].array()[0]["value"].number())
            .collect();
        assert_eq!(batch, reference);
        let passed = reference.iter().filter(|v| v.abs() <= 50e-6).count();
        assert!((48..115).contains(&passed));
        let study = |threads| {
            command(
                &[
                    "study",
                    "run",
                    "study.json",
                    "--threads",
                    threads,
                    "--out",
                    &format!("run-{threads}-{}", seed.len()),
                ],
                1,
            )
        };
        let serial = study("1");
        assert_eq!(serial, study("4"));
        let report = json::parse(&serial);
        assert_eq!(report["overall"]["passed"].number(), passed as f64);
        let sigma = report["overall"]["specs"].array()[0]["sigma"].number();
        let thermal = (4. * 1.380649e-23_f64 * 300.15 * 1000. * 5e8).sqrt();
        assert!((sigma / thermal - 1.).abs() < 0.2, "{sigma}");
    }
}

fn shard_fixture() -> Case {
    let c = Case::new();
    c.write("ss.inc", ".param shift=-0.1\n");
    c.write("ff.inc", ".param shift=0.1\n");
    c.write(
        "draws.sp",
        "* shard campaign
.param supply=1 delta=agauss(0,0.01,1)
V1 out 0 {supply+shift+temper/1k+delta}
R1 out 0 1k
.op
.end\n",
    );
    c
}

const MATRIX: &[&str] = &[
    "--netlist",
    "draws.sp",
    "--analysis",
    "dc",
    "--probe",
    "v(out)",
    "--corner",
    "ss=ss.inc",
    "--corner",
    "ff=ff.inc",
    "--set",
    "supply=1.2,1",
    "--temp",
    "27,-40",
    "--seed",
    "29",
    "--runs",
    "19",
];

#[test]
fn study_mc_10000_trials_merge_one_and_four_shards_bit_for_bit() {
    // Study shards partition PVT cases, not the trial stream within each case.
    let c = Case::new();
    c.write(
        "divider.sp",
        "* Gaussian supply\n.param v=1 dv=agauss(0,.1,1)\nVin in 0 {v+dv}\nR1 in out 1k\nR2 out 0 1k\n.end",
    );
    let capture = |index, count| {
        let part = format!("{index}/{count}");
        let dir = format!("parts-{count}/{index}");
        c.run(
            &[
                "study",
                "mc",
                "--netlist",
                "divider.sp",
                "--analysis",
                "dc",
                "--probe",
                "v(out)",
                "--set",
                "v=1,2,3,4",
                "--seed",
                "42",
                "--runs",
                "2500",
                "--threads",
                "4",
                "--shard",
                &part,
                "--campaign",
                &dir,
            ],
            0,
        );
    };
    capture(1, 1);
    std::thread::scope(|scope| {
        for i in 1..=4 {
            let capture = &capture;
            scope.spawn(move || capture(i, 4));
        }
    });
    let merge = |count| {
        let dir = format!("merged-{count}");
        let report = c.run(
            &[
                "study",
                "mc",
                "--campaign",
                &dir,
                "--merge-shards",
                &format!("parts-{count}"),
            ],
            0,
        );
        let doc = json::parse(&report);
        let overall = &doc["summary"]["overall"];
        assert_eq!(overall["passed"].number(), 10_000.);
        assert_eq!(overall["metrics"].array()[0]["count"].number(), 10_000.);
        c.campaign_result(&dir, report)
    };
    assert_eq!(merge(1), merge(4));
    for file in ["trials.zlg", "report.json", "report.csv"] {
        let data = |k| fs::read(c.0.join(format!("merged-{k}/{file}"))).unwrap();
        assert!(data(1) == data(4), "{file}");
    }
}

#[test]
fn campaign_shards_preserve_every_trial_word_and_canonical_reports() {
    let c = shard_fixture();
    let run = |dir: &str, threads: &str, extra: &[&str]| {
        c.run(
            &[
                &["study", "mc"][..],
                MATRIX,
                &[
                    "--spec",
                    "v(out) > 0.7",
                    "--threads",
                    threads,
                    "--campaign",
                    dir,
                ],
                extra,
            ]
            .concat(),
            0,
        )
    };
    let full = c.campaign_result("full", run("full", "1", &[]));
    for m in [1, 3, 4, 10] {
        let root = format!("parts-{m}");
        let mut files = Vec::new();
        for k in 1..=m {
            let dir = format!("{root}/{k}");
            let part = format!("{k}/{m}");
            let text = run(&dir, ["1", "4", "8"][(k - 1) % 3], &["--shard", &part]);
            let doc = json::parse(&text);
            let summary = &doc["summary"];
            assert_eq!(summary["shard_index"].number(), k as f64);
            assert_eq!(summary["shard_count"].number(), m as f64);
            assert_eq!(summary["total_cases"].number(), 8.);
            assert_eq!(summary["rank_top_k"].number(), 0.);
            assert!(summary["global_case_indices"]
                .array()
                .iter()
                .map(|j| j.number() as usize)
                .eq((k - 1..8).step_by(m)));
            if k > 8 {
                assert_eq!(
                    fs::metadata(c.0.join(&dir).join("trials.zlg"))
                        .unwrap()
                        .len(),
                    40
                );
            }
            files.push(format!("{dir}/shard.json"));
        }
        let dir = format!("merged-{m}");
        let mut args = vec!["study", "mc", "--campaign", &dir, "--merge-shards"];
        if m == 3 {
            args.extend(files.iter().rev().map(String::as_str));
        } else {
            args.push(&root);
        }
        assert_eq!(c.campaign_result(&dir, c.run(&args, 0)), full);
        // Serial full and canonical merged ledgers must match down to the
        // padded trial words, frame indices, checksums and fingerprint.
        for file in ["campaign.json", "report.json", "report.csv", "trials.zlg"] {
            assert_eq!(
                fs::read(c.0.join(&dir).join(file)).unwrap(),
                fs::read(c.0.join("full").join(file)).unwrap(),
                "{m}: {file}"
            );
        }
    }
}

#[test]
fn campaign_shards_reject_invalid_incomplete_or_inconsistent_inputs() {
    let c = shard_fixture();
    for bad in ["0/3", "4/3", "1/0", "abc", "-1/2", "1/2/3", "1/2.5"] {
        c.reject(&["study", "mc", "--shard", bad], 2, "--shard");
    }
    c.reject(&["study", "mc", "--shard"], 2, "--shard");
    c.reject(&["study", "mc", "--merge-shards"], 2, "--merge-shards");
    for extra in [&[][..], &["--shard", "1/1"]] {
        c.reject(
            &[
                &["study", "mc"][..],
                MATRIX,
                &["--campaign", "out", "--rank-top-k", "0"],
                extra,
            ]
            .concat(),
            2,
            "--rank-top-k requires a positive",
        );
        assert!(!c.0.join("out").exists());
    }
    let run = |dir: &str, part: &str, extra: &[&str]| {
        c.run(
            &[
                &["study", "mc"][..],
                MATRIX,
                &["--campaign", dir, "--shard", part],
                extra,
            ]
            .concat(),
            0,
        )
    };
    run("a", "1/3", &[]);
    run("b", "2/3", &[]);
    run("c", "3/3", &[]);
    run("other", "2/3", &["--spec", "v(out) > 0"]);
    run("four", "2/4", &[]);
    c.write("ff.inc", ".param shift=0.125\n");
    run("changed", "2/3", &[]);
    let reject = |paths: &[&str], message| {
        let args = [
            &["study", "mc", "--campaign", "out", "--merge-shards"][..],
            paths,
        ]
        .concat();
        c.reject(&args, 3, message);
        assert!(!c.0.join("out").exists());
    };
    reject(&["a", "c"], "missing shard 2/3");
    reject(&["a", "a", "c"], "duplicate shard 1/3");
    reject(&["a", "four", "c"], "shard_count");
    reject(&["a", "other", "c"], "fingerprint");
    reject(&["a", "changed", "c"], "fingerprint");
    let saved = c.read("b/shard.json");
    c.write("b/shard.json", &saved.replace("[1, 4, 7]", "[0, 4, 7]"));
    reject(&["a", "b", "c"], "global_case_indices");
    c.write("b/shard.json", &saved);
    let path = c.0.join("b/trials.zlg");
    let bytes = fs::read(&path).unwrap();
    fs::write(&path, &bytes[..40]).unwrap();
    reject(&["a", "b", "c"], "missing or unexpected shard chunks");
    fs::write(&path, [&bytes[..], &bytes[40..]].concat()).unwrap();
    reject(&["a", "b", "c"], "duplicate shard record");
}

#[test]
fn campaign_shards_reproduce_failed_checks_after_removing_inputs() {
    let c = shard_fixture();
    let invoke = |args: &[&str], code| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&c.0)
            .args(["study", "mc", "--json"])
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        out.stdout
    };
    let trial = |dir: &str, extra: &[&str], code| {
        invoke(
            &[MATRIX, &["--spec", "v(out) > 2", "--campaign", dir], extra].concat(),
            code,
        )
    };
    let full = c.campaign_result("full", trial("full", &[], 1));
    trial("p", &["--shard", "1/2"], 0);
    trial("q", &["--shard", "2/2"], 0);
    fs::remove_file(c.0.join("draws.sp")).unwrap();
    assert_eq!(invoke(&["--merge-shards", "q", "p"], 1), full.as_bytes());
}

// Compare against a fresh serial run. Shard capture succeeds even when the
// resulting campaign reports failed or inconclusive checks.
fn compare_shards(c: &Case, name: &str, options: &[&str], code: i32) -> json::Json {
    let run = |dir: &str, args: &[&str], expected| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&c.0)
            .args(["study", "mc", "--json", "--campaign", dir])
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(expected), "{dir}: {out:?}");
        out.stdout
    };
    let args = [
        &["--analysis", "dc", "--probe", "v(out)", "--seed", "34"][..],
        options,
    ]
    .concat();
    let full = run(name, &[&args[..], &["--threads", "1"]].concat(), code);
    let root = format!("{name}-parts");
    for k in 1..=2 {
        run(
            &format!("{root}/{k}"),
            &[&args[..], &["--shard", &format!("{k}/2"), "--threads", "4"]].concat(),
            0,
        );
    }
    let out = format!("{name}-merged");
    assert_eq!(
        c.campaign_result(&out, run(&out, &["--merge-shards", &root], code)),
        c.campaign_result(name, &full)
    );
    for file in ["campaign.json", "report.json", "report.csv", "trials.zlg"] {
        assert!(
            fs::read(c.0.join(&out).join(file)).unwrap()
                == fs::read(c.0.join(name).join(file)).unwrap(),
            "{name}: merged {file} differs from serial"
        );
    }
    json::parse(std::str::from_utf8(&full).unwrap())
}

#[test]
fn campaign_shards_use_the_global_stopping_look_and_high_sigma_proposals() {
    let c = Case::new();
    c.write(
        "normal.sp",
        "normal\nV1 out 0 {agauss(0,1,1)}\nR1 out 0 1k\n.end\n",
    );
    let normal = |name, runs, spec, options: &[&str], code| {
        compare_shards(
            &c,
            name,
            &[
                &[
                    "--netlist",
                    "normal.sp",
                    "--temp",
                    "27,-40,77",
                    "--runs",
                    runs,
                    "--spec",
                    spec,
                ][..],
                options,
            ]
            .concat(),
            code,
        )
    };
    let stop = ["--auto-stop", "--min-yield", "0.5"];
    let multi = normal("multi", "256", "v(out) < 0", &stop, 5);
    assert_eq!(multi["summary"]["points"].array().len(), 3);
    assert!(multi["summary"]["runs"].number() > 64.);
    let middle = normal("middle", "256", "v(out) < 0.6", &stop, 0);
    assert_eq!(middle["summary"]["runs"].number(), 128.);
    let early = normal(
        "early",
        "128",
        "v(out) < 6",
        &[&stop[..], &["--rank-top-k", "2"]].concat(),
        0,
    );
    assert_eq!(early["summary"]["runs"].number(), 64.);
    normal("rare", "128", "v(out) < 6", &["--high-sigma"], 5);
    normal("scaled", "128", "v(out) < 6", &["--scaled-sigma"], 5);
}

#[test]
fn campaign_shard_rankings_use_finite_samples_across_trial_statuses() {
    let c = Case::new();
    // The quadratic response exposes both sigma and the count-dependent
    // threshold. The opaque transient leaves the RC assertion undecidable.
    c.write(
        "test.sp",
        "quadratic draw
V1 out 0 {agauss(0,1,1)^2}
R1 out 0 1k
Vdraw draw 0 {agauss(0.5,1,1)}
Rcheck draw draw r='1k*(v(draw)-0.25)'
Vin in 0 PWL(0 0 1n 1)
R2 in sig 1k
C1 sig 0 1p
.tran 100p 1n
.assert v(sig) 1.1
.assert v(out) 1.1
Bopaque x 0 v=exp(-1e24*(time-0.345n)^2)
.end\n",
    );
    let report = compare_shards(
        &c,
        "ranked",
        &["--netlist", "test.sp", "--runs", "31", "--rank-top-k", "2"],
        4,
    );
    let point = &report["summary"]["points"].array()[0];
    for key in ["assertion_failures", "assertion_unknown", "solver_failures"] {
        assert!(point[key].number() > 0., "{key}");
    }
    let metric = &point["metrics"].array()[0];
    let count = metric["count"].number();
    assert_eq!(count, 31. - point["solver_failures"].number());
    let rank = &metric["ranking"];
    assert_eq!(rank["status"].string(), "nonlinear");
    assert_eq!(rank["campaign_sigma"].number(), metric["sigma"].number());
    assert_eq!(rank["threshold"].number(), 3. / (2. * count).sqrt() + 0.10);
}

#[test]
fn campaign_shards_preserve_zero_dimension_and_unsupported_proposals() {
    for (deck, dimension, veto) in [
        ("constant\nV1 out 0 1\nR1 out 0 1k\n.end\n", 0., "no_gradient"),
        (
            "simulator lang=spectre
parameters a=0 b=0
statistics { process { vary a dist=gauss std=1 vary b dist=gauss std=1 correlate param=[a b] cc=1 truncate tr=4 } }
Source (out 0) vsource dc=(a+b)\n",
            2.,
            "unsupported_distribution",
        ),
    ] {
        let c = Case::new();
        c.write("test.sp", deck);
        let report = compare_shards(
            &c,
            "rare",
            &["--netlist", "test.sp", "--runs", "31", "--high-sigma", "--spec", "v(out) < 6"],
            5,
        );
        let shard = json::parse(&c.read("rare-parts/1/shard.json"));
        let case = &shard["cases"].array()[0];
        assert_eq!(case["dimension"].number(), dimension);
        assert_eq!(case["veto"].string(), veto);
        let point = &report["summary"]["points"].array()[0];
        assert_eq!(point["reason"].string(), veto);
        if veto == "unsupported_distribution" {
            assert_eq!(point["trials"].number(), 0.);
        }
    }
}
