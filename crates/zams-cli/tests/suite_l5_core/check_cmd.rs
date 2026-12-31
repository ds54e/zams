#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

const DIVIDER: &str = "Divider
Vin in 0 2
R1 in out 1k
R2 out 0 1k
.tran 1n 2n
.end
";

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        let dir = Self(test_dir::create("zams-check"));
        dir.write("divider.sp", DIVIDER);
        dir
    }

    fn write(&self, name: &str, content: &str) {
        fs::write(self.0.join(name), content).unwrap();
    }

    fn invoke(&self, args: &[&str], code: i32) -> Output {
        let result = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(args)
            .current_dir(&self.0)
            .output()
            .unwrap();
        assert_eq!(result.status.code(), Some(code), "{args:?} {result:?}");
        result
    }

    fn check(&self, args: &[&str], code: i32) -> String {
        String::from_utf8(self.invoke(&[&["check"], args].concat(), code).stdout).unwrap()
    }

    fn reject(&self, args: &[&str]) {
        let code = if args.first() == Some(&"--manifest") || args.contains(&"missing.osdi") {
            3
        } else {
            2
        };
        let result = self.invoke(&[&["check"], args].concat(), code);
        let err = String::from_utf8(result.stderr).unwrap();
        if args.contains(&"--json") {
            assert_eq!(
                json::parse(std::str::from_utf8(&result.stdout).unwrap())["exit_code"].number(),
                f64::from(code)
            );
        } else {
            assert!(result.stdout.is_empty(), "{args:?} {err}");
        }
        assert!(
            err.starts_with("zams: ") && !err.contains("sim tstop="),
            "{args:?} {err}"
        );
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn check_help_lists_both_modes_and_gates() {
    let dir = Fixture::new();
    let overview = String::from_utf8(dir.invoke(&["--help"], 0).stdout).unwrap();
    assert!(overview
        .lines()
        .any(|line| line.trim_start().starts_with("check ")));
    let text = dir.check(&["--help"], 0);
    assert_eq!(text, dir.check(&["-h"], 0));
    for item in [
        "zams check --manifest FILE",
        "zams check --netlist FILE",
        "--threads N",
        "--determinism-threads 1,4",
        "0 ULP",
        "--json",
        "--probe EXPR",
        "--osdi PATH",
        "--golden-csv FILE",
        "--max-abs-v VOLTS",
        "--max-abs-a AMPS",
        "schema_version 2",
        "COMPLETED",
        "INCONCLUSIVE",
        "--preset cx|ax|mx",
        "golden_csv",
        "--incremental",
        "--cache-dir DIR",
        "--prefix-time SEC",
        "--verify-cold",
    ] {
        assert!(text.contains(item), "missing {item} in {text}");
    }
}

#[test]
fn single_deck_default_probes_and_bad_probe() {
    let dir = Fixture::new();
    let output = dir.check(&["--netlist", "divider.sp"], 0);
    assert!(output.contains("COMPLETED divider") && output.contains("csv_sha256="));
    let output = dir.check(
        &["--netlist", "divider.sp", "--probe", "v(unknown)", "--json"],
        3,
    );
    assert!(output.contains(r#""status":"ERROR""#));
    assert!(output.contains("unknown"));
    assert!(output.contains(r#""csv_sha256":null"#));
}

#[test]
fn default_probes_match_sim_without_writing_deck_outputs() {
    let dir = Fixture::new();
    dir.write(
        "control.sp",
        &DIVIDER.replace(".end", ".control\nrun\nwrite out.raw\nquit\n.endc\n.end"),
    );
    dir.write("out.raw", "preserve me");
    let csv = dir.invoke(
        &[
            "sim",
            "--netlist",
            "divider.sp",
            "--probe",
            "v(in),v(out),i(vin)",
        ],
        0,
    );
    let path = dir.0.join("expected.csv");
    fs::write(&path, csv.stdout).unwrap();
    let expected = zams_osdi::OsdiLibrary::file_sha256(&path).unwrap();
    let text = dir.check(
        &[
            "--netlist",
            "control.sp",
            "--determinism-threads",
            "1,2",
            "--json",
        ],
        0,
    );
    assert!(
        text.contains(&format!(r#""csv_sha256":"{expected}""#)),
        "{text}"
    );
    assert!(text.contains(r#""max_abs_error":null,"determinism_0_ulp":true"#));
    assert_eq!(
        fs::read_to_string(dir.0.join("out.raw")).unwrap(),
        "preserve me"
    );
}

#[test]
fn determinism_matches_sim_csv_sha256_and_json_schema() {
    let dir = Fixture::new();
    let args = [
        "--netlist",
        "divider.sp",
        "--probe",
        "v(in),v(out)",
        "--preset",
        "ax",
    ];
    let sim = dir.invoke(&[&["sim"][..], &args].concat(), 0);
    assert!(sim.stderr.is_empty(), "{sim:?}");
    assert!(sim.stdout.starts_with(b"time_s,v(in),v(out)\n"));
    let path = dir.0.join("gold.csv");
    fs::write(&path, sim.stdout).unwrap();
    let digest = zams_osdi::OsdiLibrary::file_sha256(&path).unwrap();
    let output = dir.invoke(
        &[
            &["check"][..],
            &args,
            &[
                "--golden-csv",
                "gold.csv",
                "--max-abs-v",
                "0",
                "--determinism-threads",
                "1,2",
                "--json",
            ],
        ]
        .concat(),
        0,
    );
    assert!(output.stderr.is_empty(), "{output:?}");
    let text = String::from_utf8(output.stdout).unwrap();
    assert!(text.starts_with(r#"{"schema":"zams.result/2","#));
    let report = &json::parse(&text)["summary"];
    assert!(matches!(report["passed"], Json::True));
    assert_eq!(report["total"].number(), 1.);
    assert_eq!(report["failed"].number(), 0.);
    let [case] = report["cases"].array() else {
        panic!("{text}")
    };
    assert_eq!(case["name"].string(), "divider");
    assert_eq!(case["status"].string(), "PASS");
    assert_eq!(case["max_abs_error"].number(), 0.);
    assert!(matches!(case["determinism_0_ulp"], Json::True));
    assert_eq!(case["csv_sha256"].string(), digest);
    assert!(case["wall_s"].number() >= 0.);
}

#[test]
fn golden_device_currents_round_trip_and_use_ampere_limits() {
    let dir = Fixture::new();
    let divider = "divider\nV1 in 0 DC 1 AC 1\nR1 in out 1k\nR2 out 0 1k\n.save v(out) @r1[i]\n";
    let mos = "MOS\nVg g 0 1 AC 1\nVd d 0 1\nM1 d g 0 0 nm w=10u l=1u\n.model nm nmos level=1 vto=0.5 kp=100u\n";
    for (command, analysis, body, card, current) in [
        ("dc", "dc", divider, ".dc V1 0 2 1", "i(@r1[i])"),
        ("ac", "ac", divider, ".ac lin 2 1k 2k", "i(@r1[i])"),
        ("sim", "tran", divider, ".tran 1n 2n", "i(@r1[i])"),
        (
            "dc",
            "dc",
            mos,
            ".save v(d)\n.option savecurrents\n.dc Vg 0 2 1",
            "i(@m1[id])",
        ),
        (
            "ac",
            "ac",
            mos,
            ".save v(g) @m1[id]\n.ac lin 2 0 1k",
            "i(@m1[id])",
        ),
    ] {
        dir.write("device.sp", &format!("{body}{card}\n.end\n"));
        let csv =
            String::from_utf8(dir.invoke(&[command, "--netlist", "device.sp"], 0).stdout).unwrap();
        assert!(csv.lines().next().unwrap().contains(current), "{csv}");
        dir.write("gold.csv", &csv);
        let args = [
            "--analysis",
            analysis,
            "--netlist",
            "device.sp",
            "--golden-csv",
            "gold.csv",
        ];
        assert!(dir.check(&args, 0).contains("PASS"));
        if analysis == "tran" {
            let cached = [
                &args[..],
                &["--incremental", "--cache-dir", "cache", "--verify-cold"],
            ]
            .concat();
            for _ in 0..2 {
                assert!(dir.check(&cached, 0).contains("PASS"));
            }
        }
        if command == "dc" && body == divider {
            dir.write("gold.csv", &csv.replace("0.0005", "0.00051"));
            let out = dir.invoke(
                &[&["check", "--probe", "v(out),i(@r1[i])"][..], &args].concat(),
                1,
            );
            let error = String::from_utf8(out.stderr).unwrap();
            assert!(
                error.contains("i(@r1[i])") && error.contains(" A exceeds"),
                "{error}"
            );
        }
    }
}

#[test]
fn issue_1898_golden_csv_checks_device_columns_in_their_own_units() {
    let dir = Fixture::new();
    let deck = "devices\nV1 in 0 DC 1 PULSE(1 2 1n 1n 1n 5n 20n)\nR1 in out 1k\nR2 out 0 1k\n\
                M1 out in 0 0 mm w=10u l=1u\n.model mm nmos level=1 vto=0.5 kp=100u\n";
    for (command, analysis, card, devices, unit) in [
        ("dc", "dc", ".dc V1 0 2 1", "@m1[gm] @m1[vgs] @m1[vth]", "S"),
        ("sim", "tran", ".tran 1n 10n", "@r1[p]", "W"),
    ] {
        dir.write(
            "device.sp",
            &format!("{deck}.save {devices} @r1[resistance] v(out) @r1[i]\n{card}\n.end\n"),
        );
        let csv = String::from_utf8(dir.invoke(&[command, "device.sp"], 0).stdout).unwrap();
        let header = csv.lines().next().unwrap();
        let probe = header.split_once(',').unwrap().1;
        // The first signal is bare, even for DC where the number of sweep axes varies.
        assert!(probe.starts_with('@'), "{header}");
        dir.write("gold.csv", &csv);
        let args = [
            "--analysis",
            analysis,
            "--netlist",
            "device.sp",
            "--golden-csv",
            "gold.csv",
        ];
        let text = dir.check(
            &[&args[..], &["--determinism-threads", "1,4", "--json"]].concat(),
            0,
        );
        let report = json::parse(&text);
        let case = &report["summary"]["cases"].array()[0];
        assert_eq!(case["status"].string(), "PASS");
        assert!(matches!(case["determinism_0_ulp"], Json::True));
        for key in [unit, "ohm", "V", "A"] {
            assert_eq!(case["max_error_by_unit"][key].number(), 0.);
        }

        // A changed device sample must fail even when every voltage and current agrees.
        let mut lines = csv.lines();
        lines.next();
        let mut row: Vec<_> = lines.next().unwrap().split(',').collect();
        row[1] = "1";
        dir.write(
            "gold.csv",
            &format!(
                "{header}\n{}\n{}\n",
                row.join(","),
                lines.collect::<Vec<_>>().join("\n")
            ),
        );
        let out = dir.invoke(&[&["check", "--probe", probe][..], &args].concat(), 1);
        let error = String::from_utf8(out.stderr).unwrap();
        assert!(
            error.contains(probe.split(',').next().unwrap())
                && error.contains(&format!(" {unit} exceeds")),
            "{error}"
        );
    }
}

#[test]
fn golden_columns_align_by_name_and_report_the_largest_error() {
    let dir = Fixture::new();
    dir.write(
        "gold.csv",
        "time_s,V(out),v(in)\n1e-9,1.0002,2\n2e-9,1,1.9992\n",
    );
    let args = [
        "--netlist",
        "divider.sp",
        "--probe",
        "v(in),v(out)",
        "--golden-csv",
        "gold.csv",
    ];
    let text = dir.check(&args, 0);
    assert!(text.contains("PASS") && text.contains("max_abs_error="));
    let text = dir.check(
        &[
            &args[..],
            &[
                "--max-abs-v",
                "1e-4",
                "--json",
                "--determinism-threads",
                "1,2",
            ],
        ]
        .concat(),
        1,
    );
    let report = &json::parse(&text)["summary"];
    assert!(matches!(report["passed"], Json::False));
    assert_eq!(report["failed"].number(), 1.);
    let case = &report["cases"].array()[0];
    assert_eq!(case["status"].string(), "FAIL");
    assert!((case["max_abs_error"].number() - 8e-4).abs() < 1e-12);
    assert!(matches!(case["determinism_0_ulp"], Json::True));
}

#[test]
fn golden_grid_accepts_decimal_step_roundoff() {
    let dir = Fixture::new();
    dir.write("steps.sp", &DIVIDER.replace("1n 2n", "1n 4n"));
    // The third print time is the product 3 * 1e-9, one ULP above 3e-9.
    dir.write(
        "steps.csv",
        "time_s,v(out)\n1e-9,1\n2e-9,1\n3e-9,1\n4e-9,1\n",
    );
    let text = dir.check(&["--netlist", "steps.sp", "--golden-csv", "steps.csv"], 0);
    assert!(text.contains("PASS steps"));
}

#[test]
fn golden_sweep_coordinates_are_independent_of_voltage_tolerance_and_determinism() {
    let dir = Fixture::new();
    dir.write(
        "sweep.sp",
        &DIVIDER.replace("Vin in 0 2", ".step param level list 2 4\nVin in 0 {level}"),
    );
    let csv = "level,time_s,v(out)\n2,1e-9,1\n2,2e-9,1\n4,1e-9,2\n4,2e-9,2\n";
    let args = [
        "--netlist",
        "sweep.sp",
        "--golden-csv",
        "sweep.csv",
        "--determinism-threads",
        "1,2",
        "--json",
    ];
    dir.write("sweep.csv", csv);
    dir.check(&args, 0);
    dir.write("sweep.csv", &csv.replace("4,2e-9", "4.0001,2e-9"));
    let text = dir.check(&args, 5);
    assert!(text.contains(r#""status":"INCONCLUSIVE""#));
    assert!(text.contains(r#""max_abs_error":null,"determinism_0_ulp":true"#));
}

#[test]
fn golden_grid_and_samples_fail_closed() {
    let dir = Fixture::new();
    for csv in [
        "time_s,v(out)\n",
        "time_s,v(out)\n1e-9,1\n",
        "time_s,v(out)\n1e-9,1\n2e-9,1\n3e-9,1\n",
        "time_s,v(out)\n1.5e-9,1\n2e-9,1\n",
        "time_s,v(out)\n1e-9,1\n2e-9,NaN\n",
        "time_s,v(out)\n1e-9,1\n2e-9,1,1\n",
        "time_s,v(in)\n1e-9,1\n2e-9,1\n",
        "time_s,v(out),v(out)\n1e-9,1,1\n2e-9,1,1\n",
    ] {
        dir.write("bad.csv", csv);
        let text = dir.check(
            &[
                "--netlist",
                "divider.sp",
                "--probe",
                "v(out)",
                "--golden-csv",
                "bad.csv",
            ],
            5,
        );
        assert!(text.contains("INCONCLUSIVE"), "{csv} {text}");
    }
}

#[test]
fn manifest_uses_relative_paths_preserves_order_and_continues_after_failure() {
    let dir = Fixture::new();
    fs::create_dir(dir.0.join("cases")).unwrap();
    dir.write(
        "cases/native.scs",
        "simulator lang=spectre
supply (a 0) vsource dc=1
load (a 0) resistor r=1k
run tran step=1n stop=2n
",
    );
    dir.write("cases/tt.csv", "time_s,v(out)\n1e-9,1.001\n2e-9,1\n");
    dir.write(
        "cases/list.json",
        r#"{"schema_version":2,"cases":[
        {"name":"z","netlist":"../divider.sp","golden_csv":"tt.csv","max_abs_v":0.002},
        {"name":"a\"b","netlist":"native.scs","probe":"v(a)","preset":"mx"}
    ]}"#,
    );
    let args = ["--manifest", "cases/list.json", "--threads", "2", "--json"];
    let text = dir.check(&args, 0);
    let summary = &json::parse(&text)["summary"];
    assert!(matches!(summary["passed"], Json::True));
    assert_eq!(
        (
            summary["total"].number(),
            summary["failed"].number(),
            summary["completed"].number()
        ),
        (2., 0., 1.)
    );
    assert!(text.find(r#""name":"z""#).unwrap() < text.find(r#""name":"a\"b""#).unwrap());
    assert!(text.contains(r#""max_abs_error":null,"determinism_0_ulp":null"#));
    dir.write("cases/tt.csv", "time_s,v(out)\n1e-9,1.1\n2e-9,1\n");
    let text = dir.check(&args, 1);
    let summary = &json::parse(&text)["summary"];
    assert!(matches!(summary["passed"], Json::False));
    assert_eq!(
        (summary["total"].number(), summary["failed"].number()),
        (2., 1.)
    );
    assert!(text.contains(r#""name":"z","status":"FAIL""#));
    assert!(text.contains(r#""name":"a\"b","status":"COMPLETED""#));
}

#[test]
fn manifest_rejects_invalid_later_cases_before_running_any() {
    let dir = Fixture::new();
    dir.write("ref.csv", "time_s,v(out)\n1e-9,1\n2e-9,1\n");
    let args = ["--manifest", "list.json", "--json"];
    for bad in [
        r#"{"name":"first","netlist":"divider.sp"}"#,
        r#"{"name":"bad","netlist":"divider.sp","other":true}"#,
        r#"{"name":"bad","netlist":"divider.sp","name":"other"}"#,
        r#"{"name":"bad","netlist":"divider.sp","max_abs_v":0.1}"#,
        r#"{"name":"bad","netlist":"divider.sp","golden_csv":"ref.csv","max_abs_v":"0.1"}"#,
        r#"{"name":"bad","netlist":"divider.sp","golden_csv":"ref.csv","max_abs_v":-1}"#,
        r#"{"name":"bad","netlist":"divider.sp","golden_csv":"ref.csv","max_abs_v":1e999}"#,
        r#"{"name":"bad","netlist":"divider.sp","preset":"xx"}"#,
        r#"{"name":"bad","netlist":"divider.sp","probe":"v()"}"#,
        r#"{"name":"bad","netlist":"divider.sp","probe":"v(out),V(OUT)"}"#,
        r#"{"name":"bad"}"#,
        r#"{"netlist":"divider.sp"}"#,
    ] {
        dir.write(
            "list.json",
            &format!(r#"{{"schema_version":2,"cases":[{{"name":"first","netlist":"divider.sp","golden_csv":"ref.csv"}},{bad}]}}"#),
        );
        dir.reject(&args);
    }
    for text in [
        "{}",
        "{",
        r#"{"cases":[]}"#,
        r#"{"schema_version":2,"cases":[]}"#,
        r#"{"cases":[{"name":"ok","netlist":"divider.sp"}]}"#,
        r#"{"schema_version":2,"cases":[{"name":"ok","netlist":"divider.sp"}],"extra":0}"#,
        r#"{"schema_version":2,"cases":[{"name":"ok","netlist":"divider.sp"}]} trailing"#,
    ] {
        dir.write("list.json", text);
        dir.reject(&args);
    }
    // Missing files are per-case evidence errors in schema v2.
    dir.write(
        "list.json",
        r#"{"schema_version":2,"cases":[
        {"name":"valid","netlist":"divider.sp","golden_csv":"ref.csv"},
        {"name":"deck","netlist":"missing.sp"},
        {"name":"reference","netlist":"divider.sp","golden_csv":"missing.csv"}
    ]}"#,
    );
    let text = dir.check(&args, 3);
    assert!(text.contains(r#""name":"valid","status":"PASS""#));
    assert_eq!(
        json::parse(&text)["summary"]["cases"]
            .array()
            .iter()
            .filter(|c| c["status"].string() == "INCONCLUSIVE")
            .count(),
        2
    );
}

#[test]
fn invalid_flags_do_not_run_a_partial_check() {
    let dir = Fixture::new();
    dir.reject(&[]);
    dir.reject(&["--manifest", "missing.json"]);
    for pair in [
        ["--manifest", "other.json"],
        ["--preset", "bad"],
        ["--osdi", "missing.osdi"],
        ["--max-abs-v", "NaN"],
        ["--max-abs-v", "-1"],
        ["--threads", "0"],
        ["--threads", "257"],
        ["--determinism-threads", "1"],
        ["--determinism-threads", "1,1"],
        ["--determinism-threads", "1,0"],
        ["--determinism-threads", "1,21"],
        ["--determinism-threads", "2,3"],
        ["--determinism-threads", "1,"],
        ["--json", "--json"],
    ] {
        dir.reject(&[&["--netlist", "divider.sp"][..], &pair].concat());
    }
}

const INCREMENTAL: &[&str] = &["--incremental", "--cache-dir", "cache", "--json"];

fn checkpoints(dir: &Fixture) -> Vec<PathBuf> {
    fs::read_dir(dir.0.join("cache"))
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|ext| ext == "zprefix"))
        .collect()
}

#[test]
fn incremental_reuses_only_the_unchanged_prefix_and_verifies_the_edited_csv() {
    let dir = Fixture::new();
    let deck = "RC transient
.param resistance=1k
Vin in 0 PWL(0 0 1n 1 6n 1 7n 0.5 10n 0.5)
R1 in out {resistance}
C1 out 0 1p
.meas tran early find v(out) at=2n
.tran 1n 10n
.end
";
    let args = [
        INCREMENTAL,
        &[
            "--netlist",
            "rc.sp",
            "--probe",
            "v(in),v(out)",
            "--prefix-time",
            "4.25e-9",
        ],
    ]
    .concat();
    dir.write("rc.sp", deck);
    let first = dir.check(&args, 0);
    assert!(first.contains(r#""cache_hit":false"#), "{first}");
    let files = checkpoints(&dir);
    assert_eq!(files.len(), 1);
    let original = fs::read(&files[0]).unwrap();

    let edited = deck.replace("0.5", "0.25");
    dir.write("rc.sp", &edited);
    let verified = [&args[..], &["--verify-cold"]].concat();
    let hit = dir.check(&verified, 0);
    assert!(hit.contains(r#""cache_hit":true"#), "{hit}");
    assert!(hit.contains(r#""verify_cold_0_ulp":true"#), "{hit}");
    assert!(hit.contains(r#""status":"PASS""#));
    let digest = |s: &str| s.split_once(r#""csv_sha256":""#).unwrap().1[..64].to_owned();
    assert_ne!(digest(&first), digest(&hit));
    assert_eq!(checkpoints(&dir), files);
    assert_eq!(fs::read(&files[0]).unwrap(), original);
    let warm = dir.check(&args, 0);
    assert!(warm.contains(r#""cache_hit":true"#));
    assert_eq!(digest(&warm), digest(&hit));
    for output in [&hit, &warm] {
        let speedup = output.split_once(r#""speedup_vs_cold":"#).unwrap().1;
        assert!(speedup.split(',').next().unwrap().parse::<f64>().unwrap() > 0.);
    }

    for change in [
        edited.replace("resistance=1k", "resistance=2k"),
        edited.replace("1n 1", "1n 2"),
    ] {
        dir.write("rc.sp", &change);
        let miss = dir.check(&verified, 0);
        assert!(miss.contains(r#""cache_hit":false"#), "{miss}");
        assert!(miss.contains(r#""verify_cold_0_ulp":true"#));
        assert_ne!(digest(&miss), digest(&hit));
    }
    assert_eq!(checkpoints(&dir).len(), 3);
}

#[test]
fn incremental_manifest_midpoint_and_explicit_cut_preserve_full_golden_csv() {
    let dir = Fixture::new();
    dir.write("gold.csv", "time_s,v(out)\n1e-9,1\n2e-9,1\n");
    dir.write(
        "list.json",
        r#"{"schema_version":2,"cases":[
        {"name":"auto","netlist":"divider.sp","golden_csv":"gold.csv","max_abs_v":0},
        {"name":"early","netlist":"divider.sp","golden_csv":"gold.csv","prefix_time":5e-10},
        {"name":"midpoint","netlist":"divider.sp","golden_csv":"gold.csv","prefix_time":1e-9}
    ]}"#,
    );
    let args = [
        INCREMENTAL,
        &[
            "--manifest",
            "list.json",
            "--determinism-threads",
            "1,2",
            "--verify-cold",
        ],
    ]
    .concat();
    let first = dir.check(&args, 0);
    assert_eq!(first.matches(r#""cache_hit":false"#).count(), 2, "{first}");
    assert_eq!(first.matches(r#""cache_hit":true"#).count(), 1);
    assert_eq!(checkpoints(&dir).len(), 4);
    let second = dir.check(&args, 0);
    let report = &json::parse(&second)["summary"];
    for case in report["cases"].array() {
        assert!(matches!(case["cache_hit"], Json::True));
        assert!(matches!(case["verify_cold_0_ulp"], Json::True));
        assert!(matches!(case["determinism_0_ulp"], Json::True));
        assert_eq!(case["max_abs_error"].number(), 0.);
    }
}

#[test]
fn incremental_mx_rejects_negative_reltol() {
    let dir = Fixture::new();
    dir.write(
        "divider.sp",
        &DIVIDER.replace(".end", ".options reltol=-1\n.end"),
    );
    // An explicit probe bypasses circuit construction during probe discovery.
    let args = [
        "check",
        "--netlist",
        "divider.sp",
        "--probe",
        "v(out)",
        "--preset",
        "mx",
    ];
    let output = dir.invoke(&[&args[..], INCREMENTAL].concat(), 5);
    assert!(String::from_utf8_lossy(&output.stderr).contains("invalid Newton tolerance"));
    assert!(String::from_utf8_lossy(&output.stdout).contains(r#""status":"INCONCLUSIVE""#));
}

#[test]
fn incremental_invalid_options_and_corrupt_checkpoint_fail_closed() {
    let dir = Fixture::new();
    let deck = ["--netlist", "divider.sp"];
    for flag in [
        &["--verify-cold"][..],
        &["--cache-dir", "cache"],
        &["--prefix-time", "1n"],
        &["--incremental"],
    ] {
        dir.reject(&[&deck[..], flag].concat());
    }
    let args = [INCREMENTAL, &deck].concat();
    for bad in ["0", "-1", "NaN"] {
        dir.reject(&[&args[..], &["--prefix-time", bad]].concat());
    }
    dir.check(&[&args[..], &["--prefix-time", "2e-9"]].concat(), 5);
    dir.check(&args, 0);
    let file = checkpoints(&dir).pop().unwrap();
    for path in [file.with_extension("zcheck"), file] {
        fs::write(&path, b"incomplete").unwrap();
        let miss = dir.check(&args, 0);
        assert!(miss.contains(r#""cache_hit":false"#));
        assert!(dir.check(&args, 0).contains(r#""cache_hit":true"#));
    }
}

#[test]
fn verify_cold_rejects_a_different_prefix_sample_even_with_valid_checksums() {
    let dir = Fixture::new();
    let args = [
        INCREMENTAL,
        &["--netlist", "divider.sp", "--probe", "v(out)"],
    ]
    .concat();
    dir.check(&args, 0);
    let path = checkpoints(&dir).pop().unwrap().with_extension("zcheck");
    let mut entry = fs::read(&path).unwrap();

    // Model a well-formed stale result. Move 1 V by one ULP and preserve
    // the output checksum so only the independent cold run detects it.
    let from = format!(",{:.17e}", 1_f64);
    let to = format!(",{:.17e}", 1_f64.next_up());
    let row = entry
        .windows(from.len())
        .position(|s| s == from.as_bytes())
        .unwrap();
    entry[row..row + from.len()].copy_from_slice(to.as_bytes());
    entry.truncate(entry.len() - 64);
    fs::write(&path, &entry).unwrap();
    entry.extend(
        zams_osdi::OsdiLibrary::file_sha256(&path)
            .unwrap()
            .as_bytes(),
    );
    fs::write(&path, entry).unwrap();

    let text = dir.check(&[&args[..], &["--verify-cold"]].concat(), 1);
    assert!(text.contains(r#""cache_hit":true"#), "{text}");
    assert!(text.contains(r#""verify_cold_0_ulp":false"#));
    assert!(text.contains(r#""status":"FAIL""#));
}

#[test]
fn incremental_sweep_matches_sim_and_respects_prefix_overrides() {
    let dir = Fixture::new();
    dir.write(
        "sweep.sp",
        &DIVIDER.replace("Vin in 0 2", ".step param level list 2 4\nVin in 0 {level}"),
    );
    dir.write(
        "list.json",
        r#"{"schema_version":2,"prefix_time":5e-10,"cases":[
            {"name":"sweep","netlist":"sweep.sp","probe":"v(out),i(vin)","preset":"mx"}
        ]}"#,
    );
    let base = [
        "--netlist",
        "sweep.sp",
        "--probe",
        "v(out),i(vin)",
        "--preset",
        "mx",
    ];
    let csv = dir.invoke(&[&["sim"][..], &base].concat(), 0).stdout;
    let reference = dir.0.join("sim.csv");
    fs::write(&reference, csv).unwrap();
    let expected = zams_osdi::OsdiLibrary::file_sha256(&reference).unwrap();

    let manifest = [INCREMENTAL, &["--manifest", "list.json", "--verify-cold"]].concat();
    let cold = dir.check(&manifest, 0);
    assert!(cold.contains(r#""cache_hit":false"#));
    assert_eq!(checkpoints(&dir).len(), 2);
    let hit = dir.check(
        &[
            INCREMENTAL,
            &base,
            &["--prefix-time", "5e-10", "--verify-cold"],
        ]
        .concat(),
        0,
    );
    assert!(hit.contains(r#""cache_hit":true"#), "{hit}");
    assert!(hit.contains(r#""verify_cold_0_ulp":true"#), "{hit}");
    assert!(
        hit.contains(&format!(r#""csv_sha256":"{expected}""#)),
        "{hit}"
    );
    let changed = dir.check(&[&manifest[..], &["--prefix-time", "1e-9"]].concat(), 0);
    assert!(changed.contains(r#""cache_hit":false"#));
    assert_eq!(checkpoints(&dir).len(), 4);
}

const SCOPE_PAIR: &str = "simulator lang=spectre
statistics { process { vary dv dist=gauss std=1 } mismatch { vary dv dist=gauss std=1 } }
parameters dv=0
subckt cell (p)
drive (p 0) vsource dc=dv
ends
A (a) cell
B (b) cell
";

#[test]
fn stat_scope_reports_shared_process_and_independent_mismatch() {
    let dir = Fixture::new();
    dir.write("pair.scs", SCOPE_PAIR);
    let args = ["scope", "pair.scs", "--seed", "42", "--json"];
    let result = dir.check(&args, 0);
    assert_eq!(dir.check(&args, 0), result);
    let doc = json::parse(&result);
    assert_eq!(doc["schema"].string(), "zams.result/2");
    assert_eq!(doc["status"].string(), "PASS");
    let summary = &doc["summary"]["stat_scope"];
    assert_eq!(summary["process"].number(), 1.);
    assert_eq!(summary["mismatch"].number(), 1.);
    assert_eq!(summary["active_sites"].number(), 3.);
    assert_eq!(doc["checks"].array().len(), 2);
    for mode in ["process", "mismatch"] {
        let text = dir.check(&["scope", "pair.scs", "--variation", mode, "--json"], 0);
        assert_eq!(json::parse(&text)["checks"].array().len(), 1);
    }
}

#[test]
fn stat_scope_tracks_bound_w_line_parameters_and_ports() {
    let dir = Fixture::new();
    let model = ".model wire W MODELTYPE=RLGC N=1 Lo=50n Co=20p";
    let line = "W1 N=1 a 0 b 0 RLGCMODEL=wire L=1";
    for (device, cards) in [
        ("w1", format!("{model}\n{line}").replace("L=1", "L={d}")),
        ("w1", format!("{model}\n{line}").replace("20p", "{20p*d}")),
        ("p1", "P1 a 0 port=1 z0={50*d}".into()),
        ("p1", "P1 a 0 port=1 z0=50 dc={d}".into()),
    ] {
        dir.write(
            "rf.sp",
            &format!("rf\n.param d=agauss(1,.01,1)\n{cards}\n.end\n"),
        );
        let report = json::parse(&dir.check(&["scope", "rf.sp", "--json"], 0));
        assert_eq!(report["checks"].array()[0]["object"].string(), device);
    }
    let unused = ".model other W MODELTYPE=RLGC N=1 Lo=50n Co={20p*d}";
    dir.write(
        "unused.sp",
        &format!("rf\n.param d=agauss(1,.01,1)\n{model}\n{unused}\n{line}\n.end\n"),
    );
    assert!(dir
        .check(&["scope", "unused.sp"], 1)
        .contains("unused or shadowed"));
}

#[test]
fn stat_scope_checks_w_line_siblings_even_with_another_live_use() {
    let dir = Fixture::new();
    let pair = "pair
.model wire W MODELTYPE=RLGC N=1 Lo=50n Co=20p
.subckt cell a b params: d=agauss(1,.01,1)
W1 N=1 a 0 b 0 RLGCMODEL=wire L={d}
.ends
xa x y cell
xb m n cell
.end
";
    dir.write("pair.sp", pair);
    let doc = json::parse(&dir.check(&["scope", "pair.sp", "--json"], 0));
    assert_eq!(doc["summary"]["stat_scope"]["active_sites"].number(), 2.);
    assert_eq!(doc["checks"].array().len(), 2);
    for (check, name) in doc["checks"].array().iter().zip(["xa.w1", "xb.w1"]) {
        assert_eq!(check["kind"].string(), "mismatch");
        assert_eq!(check["object"].string(), name);
    }
    let partial = pair
        .replace(" params: d=agauss(1,.01,1)", "")
        .replace(
            ".subckt",
            ".param d=agauss(1,.01,1)\nRcheck z 0 {1k*d}\n.subckt",
        )
        .replace("xb m n cell", "xb m n cell d=1");
    dir.write("partial.sp", &partial);
    let msg = dir.check(&["scope", "partial.sp"], 1);
    assert!(
        msg.contains("process draw reaches xa.w1 but is shadowed at xb.w1"),
        "{msg}"
    );
}

#[test]
fn stat_scope_ignores_sign_changes_on_a_zeroed_draw() {
    let dir = Fixture::new();
    dir.write(
        "zero.sp",
        "silent\n.param d=agauss(0,1,1)\nV1 out 0 {0*d}\nR1 out 0 1k\n.end\n",
    );
    let doc = json::parse(&dir.check(&["scope", "zero.sp", "--json"], 1));
    assert_eq!(doc["summary"]["stat_scope"]["active_sites"].number(), 0.);
    assert!(doc["checks"].array()[0]["reason"]
        .string()
        .contains("unused"));
}

#[test]
fn stat_scope_isolates_dead_and_overridden_draws() {
    let dir = Fixture::new();
    let pair = "pair
.param shared=agauss(1000,10,1)
.subckt cell p params: delta=agauss(0,1,1)
r1 p 0 {shared+delta}
.ends
xa a cell
xb b cell
.end
";
    dir.write(
        "product.sp",
        "product\n.param a=agauss(0,1,1) b=agauss(0,1,1)\nv1 x 0 {a*b}\n.end\n",
    );
    dir.check(&["scope", "product.sp"], 0);
    dir.write("pair.sp", pair);
    assert!(dir.check(&["scope", "pair.sp"], 0).contains("shared"));
    dir.write(
        "unused.sp",
        &pair.replace(".end\n", ".param unused=gauss(1,0.1,1)\n.end\n"),
    );
    let text = dir.check(&["scope", "unused.sp", "--json"], 1);
    let doc = json::parse(&text);
    assert_eq!(doc["status"].string(), "FAIL");
    assert_eq!(doc["summary"]["stat_scope"]["failed"].number(), 1.);
    assert!(text.contains("unused"));
    dir.write(
        "override.sp",
        &pair.replace("xb b cell", "xb b cell delta=0"),
    );
    let text = dir.check(&["scope", "override.sp"], 1);
    assert!(
        text.contains("delta") && text.contains("shadowed"),
        "{text}"
    );
}

#[test]
fn stat_scope_rejects_collapsed_mismatch_and_partial_process_shadowing() {
    let dir = Fixture::new();
    dir.write(
        "shared.scs",
        &SCOPE_PAIR.replace(
            "parameters dv",
            "statistics { correlate dev=[A B] param=[dv] cc=1 }\nparameters dv",
        ),
    );
    assert!(dir
        .check(&["scope", "shared.scs"], 1)
        .contains("correlated"));
    dir.write(
        "parallel.scs",
        &SCOPE_PAIR.replace("A (a) cell", "A (a) cell m=4"),
    );
    dir.check(&["scope", "parallel.scs"], 0);
    dir.check(&["scope", "parallel.scs", "--variation", "process"], 0);
    dir.write(
        "partial.sp",
        "pair
.param bias=agauss(1,0.1,1)
.subckt cell p
v1 p 0 {bias}
.ends
xa a cell
xb b cell bias=2
.end
",
    );
    let text = dir.check(&["scope", "partial.sp"], 1);
    assert!(text.contains("bias") && text.contains("xb"), "{text}");
}

#[test]
fn stat_scope_preserves_positional_scope_and_classifies_errors() {
    let dir = Fixture::new();
    dir.write("scope", DIVIDER);
    assert!(dir.check(&["scope"], 0).contains("COMPLETED scope"));
    dir.check(&["scope", "--json"], 0);
    dir.check(&["scope", "divider.sp", "--variation", "foo"], 2);
    dir.check(&["scope", "divider.sp", "--seed", "-1"], 2);
    dir.check(&["scope", "absent.sp"], 3);
    dir.check(&["scope", "."], 3);
    dir.write("empty.sp", "");
    dir.check(&["scope", "empty.sp"], 3);
    dir.write("broken.sp", "invalid\nR1 x 0 {unknown}\n.end\n");
    dir.check(&["scope", "broken.sp", "--json"], 3);
}

#[test]
fn stat_scope_allows_owner_local_mismatch_in_a_differential_pair() {
    let dir = Fixture::new();
    dir.write(
        "diff.sp",
        "diff
.subckt leaf p params: d=0
r1 p 0 {1000+d}
.ends
.subckt pair a b params: dv=agauss(0,1,1)
xp a leaf d={dv}
xn b leaf d={-dv}
.ends
x1 a b pair
.end
",
    );
    let text = dir.check(&["scope", "diff.sp"], 0);
    assert!(text.contains("x1.xn.r1, x1.xp.r1"), "{text}");
}

#[test]
fn issue_1540_only_spectre_instance_copies_average_mismatch() {
    let dir = Fixture::new();
    let deck = "simulator lang=spectre
parameters dv=0
statistics { mismatch { vary dv dist=gauss std=0.02 } }
subckt cell (a b)
R1 (a b) resistor r=1k*(1+dv)
ends cell
X1 (in out) cell m=4
";
    let args = ["scope", "copies.scs", "--variation", "mismatch"];
    dir.write("copies.scs", deck);
    assert!(dir.check(&args, 0).contains("x1.r1"));
    dir.write("copies.scs", &deck.replace("(1+dv)", "(1+dv) m=3"));
    assert!(dir.check(&args, 1).contains("x1.r1 m=3 collapses"));

    dir.write("copies.sp", "shared\n.subckt cell p\n.param dv=agauss(0,1,1)\nr1 p 0 {1k+dv}\n.ends\nx1 in cell m=4\n.end\n");
    assert!(dir
        .check(&["scope", "copies.sp"], 1)
        .contains("m=4 collapses"));
}

#[test]
fn stat_scope_rejects_element_multiplier_on_a_mismatch_draw() {
    let dir = Fixture::new();
    let cell = "elem
.subckt cell p params: delta=agauss(0,1,1)
r1 p 0 {1000+delta} m=4
.ends
xa a cell
xb b cell
.end
";
    dir.write("elem.sp", cell);
    let text = dir.check(&["scope", "elem.sp"], 1);
    assert!(text.contains("xa.r1 m=4 collapses"), "{text}");
    dir.write("single.sp", &cell.replace(" m=4", ""));
    dir.check(&["scope", "single.sp"], 0);
    dir.check(&["scope", "elem.sp", "--variation", "process"], 0);
}

#[test]
fn stat_scope_retains_mismatch_copies_through_lowering() {
    let dir = Fixture::new();
    let audit = |file: &str, deck: &str, element: &str| {
        dir.write(file, deck);
        let args = ["scope", file, "--variation", "mismatch"];
        let text = dir.check(&args, 1);
        assert_eq!(
            text.matches("collapses parallel copies").count(),
            1,
            "{text}"
        );
        assert!(
            text.contains(&format!("x1.{element} m=4 collapses")),
            "{text}"
        );
        dir.write(file, &deck.replace(" m=4", " m=1"));
        dir.check(&args, 0);
    };
    for (element, card, model) in [
        ("r1", "R1 a b rm '1k*(1+0.05*p)'", ".model rm r tc1=1m"),
        (
            "r1",
            "R1 a b rm l=10u w='1u*(1+0.05*p)'",
            ".model rm r rsh=100",
        ),
        (
            "c1",
            "C1 a b cm l=10u w='1u*(1+0.05*p)'",
            ".model cm c cj=1m",
        ),
        ("g1", "G1 a b a b '1m*(1+0.05*p)'", ""),
        ("b1", "B1 a b i='1m*(1+0.05*p)*v(a,b)'", ""),
        ("f1", "Vs a c 0\nR1 c b 1k\nF1 a b Vs '1+0.05*p'", ""),
    ] {
        let deck = format!("copies\n.subckt cell a b\n.param p=agauss(0,1,1)\n{card} m=4\n.ends\nV1 n 0 1\nX1 n 0 cell\n{model}\n.op\n.end\n");
        audit("copies.sp", &deck, element);
    }
    audit(
        "cap.scs",
        "simulator lang=spectre
parameters dv=0
statistics { mismatch { vary dv dist=gauss std=0.02 } }
subckt cell (a b)
R1 (a b) resistor r=1k
C1 (b 0) capacitor c=1p*(1+dv) m=4
ends cell
V1 (in 0) vsource dc=0.7
X1 (in out) cell
R9 (out 0) resistor r=2k\n",
        "c1",
    );
}

#[test]
fn stat_scope_distinguishes_voltage_laws_and_fixed_copies() {
    let dir = Fixture::new();
    let deck = "copies
.subckt cell a b
.param p=agauss(0,1,1)
B1 mid b v='(1+0.05*p)*v(a,b)'
B2 mid b i='1m*v(mid,b)' m=4
R1 a b rm 1k m=4
.ends
V1 n 0 1
X1 n 0 cell
.model rm r tc1=1m
.op
.end
";
    let args = ["scope", "copies.sp", "--variation", "mismatch"];
    dir.write("copies.sp", deck);
    dir.check(&args, 0);
    // Local M is not valid on a voltage output, even during an audit.
    dir.write("copies.sp", &deck.replace("v(a,b)'", "v(a,b)' m=4"));
    let out = dir.invoke(&[&["check"][..], &args].concat(), 3);
    assert!(String::from_utf8_lossy(&out.stderr).contains("M requires a current output"));
}

#[test]
fn stat_scope_accepts_statistical_override_of_a_statistical_default() {
    let dir = Fixture::new();
    dir.write(
        "redraw.sp",
        "pair
.param shared=agauss(1000,10,1)
.subckt cell p params: delta=agauss(0,1,1)
r1 p 0 {shared+delta}
.ends
xa a cell
xb b cell delta={agauss(0,2,1)}
.end
",
    );
    let text = dir.check(&["scope", "redraw.sp"], 0);
    assert!(!text.contains("shadowed"), "{text}");
}

#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

fn compile_mos(flags: &[&str]) -> Fixture {
    let dir = Fixture::new();
    let source =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
    native::compile(&source, &dir.0.join("mos.osdi"), flags);
    dir
}

const FIXED_MOS: &str = "Fixed MOS geometry
pre_osdi mos.osdi
.model bin mos4
M1 d g 0 0 bin rd=0 w=1u l=1u
.end";

fn audit_fixed_mos(dir: &Fixture, code: i32) -> Json {
    dir.write("fixed.sp", FIXED_MOS);
    json::parse(&dir.check(&["--osdi-audit", "fixed.sp", "--json"], code))
}

fn audit_corner<'a>(temp: &'a Json, name: &str) -> &'a Json {
    temp["corners"]
        .array()
        .iter()
        .find(|c| c["name"].string() == name)
        .unwrap()
}

#[test]
fn osdi_audit_rejects_wrong_gate_stamp_with_valid_dc_solution() {
    // At 0.7 * Vgs > 0.8 V the mock adds 125 mS to gm without changing Id.
    // This reaches the audit's 1.2 V bias but leaves the loader's probe intact.
    let dir = compile_mos(&["-DACTIVE_G_ERROR=0.7"]);
    let doc = audit_fixed_mos(&dir, 1);
    assert_eq!(doc["exit_code"].number(), 1.);
    assert_eq!(doc["status"].string(), "FAIL");
    let summary = &doc["summary"];
    assert!(matches!(summary["certified"], Json::False));
    assert!(matches!(summary["fd_verified"], Json::False));
    assert_eq!(summary["corner_count"].number(), 75.);
    assert!(summary["failed_corners"].number() > 0.);
    assert_eq!(summary["non_finite_count"].number(), 0.);
    assert!(matches!(summary["bit_exact"], Json::True));
    assert!(summary["max_residual"].number() <= summary["residual_tol"].number());
    let temps = summary["temperatures"].array();
    assert_eq!(temps.len(), 3);
    for t in temps {
        let sat = audit_corner(t, "saturation");
        assert_eq!(sat["status"].string(), "FAIL");
        assert!((sat["id_a"].number() - 0.0032).abs() < 1e-12);
        assert!((sat["fd_gm"].number() - 0.008).abs() < 1e-12);
        assert!((sat["gm"].number() - 0.133).abs() < 1e-12);
        assert!(sat["failures"]
            .array()
            .iter()
            .any(|reason| reason.string() == "gm differs from central FD"));
    }
}

const MOS4: &str = include_str!("../../../zams-osdi/tests/osdi_mock/mock_mos4.c");

fn compile_thermal_mos(source: &str) -> Fixture {
    let dir = Fixture::new();
    // OSDI 0.3 supplies $temperature in kelvin to setup_instance. Save it on
    // the instance so eval can use it without any temperature-dependent cards.
    let device = include_str!("../../../zams-osdi/tests/osdi_mock/device.h")
        .replace("double rd,", "double temperature_k, rd,")
        .replace(
            "initialize(i,m);",
            "i->temperature_k = temp; initialize(i,m);",
        );
    dir.write("device.h", &device);
    dir.write("thermal.c", source);
    native::compile(&dir.0.join("thermal.c"), &dir.0.join("mos.osdi"), &[]);
    dir
}

#[test]
fn osdi_audit_resolves_cold_cutoff_gm_on_top_of_drain_leakage() {
    // #2109. Match the cold BSIM4 scales without requiring an external model.
    let mos = MOS4.replace(
        "double grad[N]={0};",
        "if (i->temperature_k < 240 && over < 0) {
            gm=1.275e-21; gds=1e-12;
            i->op=gds*vds + gm*vgs;
        }
        double grad[N]={0};",
    );
    let dir = compile_thermal_mos(&mos);
    dir.write(
        "cold.sp",
        "Cold cutoff
pre_osdi mos.osdi
.model bin mos4
M1 d g 0 0 bin rd=0
.end",
    );
    let run = |threads: &str| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir.0)
            .env("RAYON_NUM_THREADS", threads)
            .args([
                "check",
                "--osdi-audit",
                "cold.sp",
                "--vdd",
                "1.8",
                "--json",
                "--threads",
                threads,
            ])
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let report = run("1");
    assert_eq!(
        report,
        run("4").replacen(r#""threads":4"#, r#""threads":1"#, 1)
    );
    let doc = json::parse(&report);
    let summary = &doc["summary"];
    assert!(matches!(summary["bit_exact"], Json::True));
    assert_eq!(summary["failed_corners"].number(), 0.);
    let cold = &summary["temperatures"].array()[0];
    assert_eq!(cold["temp_c"].number(), -40.);
    let off = audit_corner(cold, "cutoff");
    assert!(matches!(off["fd_verified"], Json::True));
    assert!((off["fd_gm"].number() / 1.275e-21 - 1.).abs() < 0.02);
}

#[test]
fn osdi_audit_certifies_tiny_gate_current_and_rejects_every_bad_stamp() {
    // The MOS channel is identical in every case. Only the gate-body branch
    // changes. Even a sign reversal is well inside a fixed 1 pS allowance.
    for (current, stamp, valid) in [
        ("1e-18", "1e-18", true),
        ("1e-18", "0.", false),
        ("1e-18", "-1e-18", false),
        ("1e-18", "1.01e-18", false),
        ("0.", "0.", false),
    ] {
        let mos = MOS4.replace("stateful_mode", "igbmod").replace(
            "i->f[drain]+=i->op;",
            &format!("branch(i->f,i->g,1,3,{current}*(v[1]-v[3]),{stamp}); i->f[drain]+=i->op;"),
        );
        let dir = compile_thermal_mos(&mos);
        dir.write(
            "leak.sp",
            "Gate leakage
pre_osdi mos.osdi
.model bin mos4 igbmod=1
M1 d g 0 0 bin rd=0
.end",
        );
        let report = dir.check(&["--osdi-audit", "leak.sp", "--json"], i32::from(!valid));
        let doc = json::parse(&report);
        let summary = &doc["summary"];
        assert!(matches!(summary["igbmod_enabled"], Json::True));
        assert_eq!(summary["fd_steps_v"].array().len(), 3);
        assert!(matches!(summary["bit_exact"], Json::True));
        assert_eq!(
            summary["failed_corners"].number(),
            if valid { 0. } else { 75. }
        );
        assert_eq!(matches!(summary["certified"], Json::True), valid);
        for temp in summary["temperatures"].array() {
            assert_eq!(matches!(temp["certified"], Json::True), valid);
            for row in temp["corners"].array() {
                assert_eq!(matches!(row["fd_verified"], Json::True), valid);
                assert_eq!(matches!(row["certified"], Json::True), valid);
                assert_eq!(row["status"].string(), if valid { "PASS" } else { "FAIL" });
                if current == "0." {
                    assert!(row["failures"]
                        .array()
                        .iter()
                        .any(|e| e.string().contains("igbmod")));
                } else {
                    assert!((row["fd_dig_dvb"].number() + 1e-18).abs() < 1e-27);
                    if !valid {
                        assert!(row["failures"]
                            .array()
                            .iter()
                            .any(|e| e.string() == "dIg/dVb differs from central FD"));
                    }
                }
            }
        }
    }
}

fn temperature_dependent_mos() -> Fixture {
    let mos = MOS4.replace(
        "double beta=0.01*",
        "double beta=0.01*(i->temperature_k/300.)*",
    );
    compile_thermal_mos(&mos)
}

#[test]
fn sibling_temperatures_reach_osdi_setup_on_a_shared_model() {
    let dir = temperature_dependent_mos();
    dir.write(
        "siblings.sp",
        "OSDI device temperatures
pre_osdi mos.osdi
.options temp=125
.model bin mos4
.subckt cell d tj=27
.options temp={tj}
M1 d d 0 0 bin rd=0
.ends
V1 d1 0 1.2
V2 d2 0 1.2
V3 d3 0 1.2
X1 d1 cell tj=50
X2 d2 cell tj=77
M3 d3 d3 0 0 bin rd=0
Rx z 0 1k dtemp=0
.op",
    );
    let probes = "i(v1),i(v2),i(v3)";
    let run = |threads| {
        dir.invoke(
            &["dc", "siblings.sp", "--probe", probes, "--threads", threads],
            0,
        )
        .stdout
    };
    let csv = run("1");
    assert_eq!(csv, run("4"));
    let row = std::str::from_utf8(&csv).unwrap().lines().nth(1).unwrap();
    assert_eq!(row.split(',').count(), 3);
    // At 1.2 V the mock draws 3.2 mA at 300 K, proportional to kelvin.
    for (current, temp) in row.split(',').zip([50., 77., 125.]) {
        let expected = -0.0032 * (temp + 273.15) / 300.;
        let actual = current.parse::<f64>().unwrap();
        assert!((actual - expected).abs() < 1e-12, "{row}");
    }
}

#[test]
fn osdi_audit_propagates_kelvin_to_eval_with_fixed_geometry() {
    let dir = temperature_dependent_mos();
    let doc = audit_fixed_mos(&dir, 0);
    assert_eq!(doc["status"].string(), "PASS");
    let summary = &doc["summary"];
    assert!(matches!(
        summary["temperature_invariant_warning"],
        Json::False
    ));
    let temps = summary["temperatures"].array();
    assert_eq!(temps.len(), 3);
    for (t, celsius) in temps.iter().zip([-40., 27., 125.]) {
        assert_eq!(t["temp_c"].number(), celsius);
        assert_eq!(t["status"].string(), "PASS");
        assert_eq!(t["corner_count"].number(), 25.);
        assert!(matches!(t["bit_exact"], Json::True));
        // Linear region at Vgs = 1.2 V, Vth = 0.4 V and Vds = 60 mV.
        let row = audit_corner(t, "linear");
        let beta = 0.01 * (celsius + 273.15) / 300.;
        let gm = beta * 0.06;
        let gds = beta * (0.8 - 0.06);
        for (field, expected) in [
            ("id_a", gm * (0.8 - 0.03)),
            ("gm", gm),
            ("fd_gm", gm),
            ("gds", gds),
            ("fd_gds", gds),
        ] {
            assert!(
                (row[field].number() - expected).abs() < 1e-12,
                "{celsius} C {field}"
            );
        }
    }
}

#[test]
fn osdi_audit_distinguishes_one_ulp_in_the_hot_charge_jacobian() {
    // All reported DC metrics remain identical. Only dQg/dVg changes at 125 C.
    let mos = MOS4.replace(
        "return limited ?",
        "if (i->temperature_k > 350.) i->c[N+1] = nextafter(i->c[N+1], INFINITY);
    return limited ?",
    );
    let dir = compile_thermal_mos(&mos);
    let doc = audit_fixed_mos(&dir, 0);
    assert_eq!(doc["status"].string(), "PASS");
    assert!(matches!(
        doc["summary"]["temperature_invariant_warning"],
        Json::False
    ));
}

#[test]
fn osdi_audit_excludes_circuit_shunts() {
    let dir = compile_mos(&[]);
    let run = |options, threads| {
        dir.write(
            "mos.sp",
            &FIXED_MOS.replace(".end", &format!("{options}\n.end")),
        );
        dir.check(&["--osdi-audit", "mos.sp", "--threads", threads], 0)
    };
    let baseline = run("", "1");
    assert!(baseline.contains("PASS overall corners=75 failed_corners=0"));
    for options in [".options rshunt=1e11", ".options rshunt=1e9 cshunt=1p"] {
        for threads in ["1", "4"] {
            assert_eq!(run(options, threads), baseline);
        }
    }
}

#[test]
fn osdi_audit_warns_without_failing_for_temperature_independent_mos() {
    let dir = compile_mos(&[]);
    let doc = audit_fixed_mos(&dir, 0);
    assert_eq!(doc["status"].string(), "PASS");
    assert!(matches!(
        doc["summary"]["temperature_invariant_warning"],
        Json::True
    ));
    assert!(doc["diagnostics"]
        .array()
        .iter()
        .any(|d| d["code"].string() == "OSDI_TEMPERATURE_INVARIANT"
            && d["severity"].string() == "warning"));
    let text = dir.check(&["--osdi-audit", "fixed.sp"], 0);
    assert!(text.contains("WARNING OSDI"), "{text}");
    assert!(
        text.contains("bit-identical at all three temperatures"),
        "{text}"
    );
    assert!(text.contains("PASS overall"), "{text}");
}

fn audit_mos() -> Fixture {
    let dir = compile_mos(&[]);
    dir.write(
        "mos.sp",
        "OSDI qualification
.temp 99
.model bin mos4
.subckt cell d g
M1 d g 0 0 bin rd=10 w={1u*(1+(temper-27)*0.001)} l=1u
.ends
X1 out in cell
Rload out 0 10
Vg in 0 0
M2 out in 0 0 bin rd=0
.end",
    );
    dir
}

#[test]
fn osdi_audit_uses_bound_temperature_and_private_nodes_at_both_worker_counts() {
    let dir = audit_mos();
    let run = |threads| {
        dir.check(
            &[
                "--osdi-audit",
                "mos.sp",
                "--instance",
                "X1.M1",
                "--osdi",
                "mos.osdi",
                "--threads",
                threads,
                "--json",
            ],
            0,
        )
    };
    let first = run("1");
    assert_eq!(
        first,
        run("4").replacen(r#""threads":4"#, r#""threads":1"#, 1)
    );
    let doc = json::parse(&first);
    assert_eq!(doc["status"].string(), "PASS");
    let summary = &doc["summary"];
    assert_eq!(summary["instance"].string(), "x1.m1");
    assert_eq!(summary["corner_count"].number(), 75.);
    assert_eq!(summary["failed_corners"].number(), 0.);
    assert_eq!(doc["checks"].array().len(), 75);
    let temperatures = summary["temperatures"].array();
    assert_eq!(temperatures.len(), 3);
    for (t, temp) in temperatures.iter().zip([-40., 27., 125.]) {
        assert_eq!(t["temp_c"].number(), temp);
        assert_eq!(t["status"].string(), "PASS");
        assert!(matches!(t["bit_exact"], Json::True));
        assert_eq!(t["non_finite_count"].number(), 0.);
        assert!(t["max_residual"].number() <= summary["residual_tol"].number());
        let rows = t["corners"].array();
        assert_eq!(rows.len(), 25);
        let row = |name| audit_corner(t, name);
        assert_eq!(row("cutoff")["vgs"].number(), 0.);
        assert!(row("subthreshold")["vgs"].number() < 0.4);
        assert!(row("linear")["vds"].number() < 0.1);
        assert!(row("body_bias")["vbs"].number() < 0.);
        assert!(row("reverse")["id_a"].number() < 0.);
        let scale = 1. + (temp - 27.) * 0.001;
        let sat = row("saturation");
        assert_eq!(sat["vds"].number(), 1.2);
        assert!((sat["id_a"].number() - 0.0032 * scale).abs() < 1e-12);
        assert!((sat["gm"].number() - 0.008 * scale).abs() < 1e-12);
        for c in rows {
            assert_eq!(c["status"].string(), "PASS");
            assert!(matches!(c["bit_exact"], Json::True));
            for (analytic, fd) in [("gm", "fd_gm"), ("gds", "fd_gds"), ("gmb", "fd_gmb")] {
                let (a, b) = (c[analytic].number(), c[fd].number());
                assert!((a - b).abs() <= 1e-12 + 1e-3 * a.abs().max(b.abs()));
            }
        }
    }
    let text = dir.check(
        &[
            "--osdi-audit",
            "--netlist",
            "mos.sp",
            "--osdi",
            "mos.osdi",
            "--instance",
            "m2",
            "--temps",
            "-10,30,85",
        ],
        0,
    );
    for expected in [
        "-10 C",
        "30 C",
        "85 C",
        "PASS overall",
        "max_jac_rel_err=",
        "failed_corners=0",
    ] {
        assert!(text.contains(expected), "{text}");
    }
}

#[test]
fn osdi_audit_distinguishes_smooth_temperature_curves_from_a_step() {
    let dir = audit_mos();
    for (scale, exit) in [
        ("exp(0.03*(temper-27))", 0),
        ("1-0.00001*(temper-27)^2", 0),
        ("temper<10 ? 1 : 8", 1),
    ] {
        dir.write(
            "sweep.sp",
            &format!(
                "temperature sweep
pre_osdi mos.osdi
.model bin mos4
M1 d g 0 0 bin rd=0 w={{1u*({scale})}} l=1u
.end"
            ),
        );
        let report = dir.check(&["--osdi-audit", "sweep.sp", "--json"], exit);
        let doc = json::parse(&report);
        assert_eq!(doc["summary"]["corner_count"].number(), 75.);
        assert_eq!(report.contains("temperature discontinuity"), exit == 1);
    }
}

#[test]
fn osdi_audit_rejects_temperature_spike_without_losing_other_corners() {
    let dir = audit_mos();
    dir.write(
        "spike.sp",
        "OSDI temperature spike
pre_osdi mos.osdi
.model bin mos4
M1 d g 0 0 bin rd=0 w={temper==27 ? 2u : 1u} l=1u
.end",
    );
    let report = dir.check(&["--osdi-audit", "spike.sp", "--json"], 1);
    let doc = json::parse(&report);
    assert_eq!(doc["status"].string(), "FAIL");
    assert!(!report.contains("INCONCLUSIVE"));
    let summary = &doc["summary"];
    assert!(matches!(
        summary["temperature_invariant_warning"],
        Json::False
    ));
    assert_eq!(summary["corner_count"].number(), 75.);
    let temps = summary["temperatures"].array();
    assert_eq!(temps[0]["status"].string(), "PASS");
    assert_eq!(temps[1]["status"].string(), "FAIL");
    assert_eq!(temps[2]["status"].string(), "PASS");
    assert!(report.contains("non-monotone temperature shift"));
    assert!(summary["failed_corners"].number() > 0.);
    assert_eq!(
        summary["failed_corners"].number(),
        temps[1]["failed_corners"].number()
    );
}

#[test]
fn osdi_audit_fails_closed_for_invalid_or_missing_inputs() {
    let dir = Fixture::new();
    dir.write(
        "mos.sp",
        "native only\n.model n nmos level=1\nM1 d g 0 0 n\n.end",
    );
    for temps in [
        "NaN,27,125",
        "-40,27,inf",
        "-273.15,27,125",
        "-40,27",
        "-40,-40,125",
        "125,27,-40",
        "-40,27,125,140",
    ] {
        dir.reject(&["--osdi-audit", "mos.sp", "--temps", temps, "--json"]);
    }
    dir.reject(&["--osdi-audit", "mos.sp", "--vdd", "NaN", "--json"]);
    for flags in [&[][..], &["--osdi", "missing.osdi"][..]] {
        let report = dir.check(&[&["--osdi-audit", "mos.sp", "--json"], flags].concat(), 1);
        assert_eq!(json::parse(&report)["status"].string(), "FAIL");
    }
}

#[test]
fn osdi_audit_rejects_non_finite_model_charge_and_keeps_json_valid() {
    let dir = Fixture::new();
    let source = include_str!("../pdk/router_model.c")
        .replace("HAS_CHARGE 0", "HAS_CHARGE 1")
        .replace(
            "i->op = g * v;",
            "i->op = g * v; if (v > 1.1) i->q[0] = NAN;",
        );
    dir.write("bad_charge.c", &format!("#include <math.h>\n{source}"));
    native::compile(
        &dir.0.join("bad_charge.c"),
        &dir.0.join("bad_charge.osdi"),
        &[r#"-DMODEL_NAME="bad_charge""#],
    );
    dir.write(
        "bad.sp",
        "non-finite charge\n.model bin bad_charge\nM1 d g 0 0 bin\n.end",
    );
    let report = dir.check(
        &[
            "--osdi-audit",
            "bad.sp",
            "--osdi",
            "bad_charge.osdi",
            "--json",
        ],
        1,
    );
    let doc = json::parse(&report);
    assert_eq!(doc["status"].string(), "FAIL");
    let summary = &doc["summary"];
    assert!(matches!(
        summary["temperature_invariant_warning"],
        Json::False
    ));
    assert_eq!(summary["failed_corners"].number(), 42.);
    // High Vds occurs at the eleven gate points and three body points.
    // The failed DAE charge evaluation counts once per distinct sample.
    let samples = 1. + 6. * summary["fd_steps_v"].array().len() as f64;
    assert!(matches!(summary["certified"], Json::False));
    assert_eq!(summary["non_finite_count"].number(), 3. * 14. * samples);
    for t in summary["temperatures"].array() {
        let c = &t["corners"].array()[0];
        assert_eq!(c["status"].string(), "FAIL");
        assert_eq!(c["non_finite_count"].number(), samples);
        assert!(matches!(c["fd_verified"], Json::False));
        assert!(matches!(c["max_jac_rel_err"], Json::Null));
        assert!(matches!(t["bit_exact"], Json::False));
    }
}

#[test]
fn issue_963_current_multiplier_does_not_create_a_second_draw() {
    let dir = Fixture::new();
    for (dc, ac, m) in [
        ("", "", "1"),
        ("DC ", "AC 1", "{mm}"),
        ("DC=", "", "1"),
        ("DC ", "", "2"),
    ] {
        dir.write("draw.sp", &format!("one draw\n.param mm=1\nI1 0 o {dc}{{0.1m*(1+agauss(0,1,1)/50)}} {ac} m={m}\nRL o 0 1k\n.op\n.end"));
        let doc = json::parse(&dir.check(&["scope", "draw.sp", "--json"], i32::from(m == "2")));
        let checks = doc["checks"].array();
        assert_eq!(checks.len(), 1);
        assert_eq!(checks[0]["value"].number(), 1.);
        if m == "2" {
            assert!(checks[0]["reason"].string().contains("parallel copies"));
        }
        let output = dir.invoke(
            &["mismatch", "dc", "--netlist", "draw.sp", "--probe", "v(o)"],
            0,
        );
        let csv = String::from_utf8(output.stdout).unwrap();
        assert_eq!(csv.lines().count(), 2, "{csv}");
        assert!(
            csv.lines()
                .nth(1)
                .unwrap()
                .split(',')
                .nth(4)
                .unwrap()
                .parse::<f64>()
                .unwrap()
                > 0.
        );
    }
}

#[test]
fn scope_keeps_spectre_dc_parameter_rows_in_both_source_views() {
    let dir = Fixture::new();
    for analysis in ["t1 tran stop=1u", "a1 ac start=1 stop=10 dec=1"] {
        dir.write(
            "scan.scs",
            &format!(
                "simulator lang=spectre
parameters rl=1k rr=1k
statistics {{ mismatch {{ vary rr dist=gauss std=20 }} }}
V1 (a 0) vsource dc=1 type=pulse val0=0 val1=1 rise=1n fall=1n width=1u period=2u
R1 (a out) resistor r=rr
R2 (out 0) resistor r=rl
s0 dc param=rl start=500 stop=2k step=500
{analysis}"
            ),
        );
        let doc = json::parse(&dir.check(&["scope", "scan.scs", "--json"], 0));
        let checks = doc["checks"].array();
        assert_eq!(checks.len(), 4);
        for (point, row) in checks.iter().enumerate() {
            assert_eq!(row["point"].number(), point as f64);
            assert_eq!(row["name"].string(), "rr");
            assert_eq!(row["object"].string(), "r1");
            assert_eq!(row["value"].number(), 1.);
        }
    }
    // No thermal devices, so the nominal audit must return an empty report.
    let out = dir.invoke(&["emir", "--thermal-audit", "--netlist", "scan.scs"], 5);
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert!(doc["payload"]["thermal"].array().is_empty());
}

#[test]
fn issue_1009_stat_scope_checks_source_clauses_used_by_declared_analyses() {
    let dir = Fixture::new();
    let bias = "V1 a 0 DC {0.7+agauss(0,0.01,1)} AC 1 SIN(0.7 0.1 1k)";
    let wave = "V1 a 0 DC 1 SIN({1+agauss(0,1,1)/50} 1 1k)";
    let tran = ".tran 1u 10u";
    for (source, analysis, code) in [
        (bias, ".op", 0),
        (bias, ".dc R1 1k 2k 1k", 0),
        (bias, ".ac lin 1 1k 1k", 0),
        (bias, tran, 1),
        (wave, ".op", 1),
        (wave, tran, 0),
        (
            "I1 0 a DC {1m+agauss(0,10u,1)} AC 1 PULSE(1m 2m 0 1n 1n 1u 2u)",
            ".op",
            0,
        ),
        (
            "V1 a 0 DC {agauss(1,.1,1)} SIN({agauss(2,.1,1)} 1 1k)",
            ".op\n.tran 1u 10u",
            0,
        ),
    ] {
        dir.write(
            "bias.sp",
            &format!("independent clauses\n{source}\nR1 a 0 1k\n{analysis}\n.end"),
        );
        let doc = json::parse(&dir.check(&["scope", "bias.sp", "--json"], code));
        assert_eq!(
            doc["checks"].array().len(),
            if analysis.contains('\n') { 2 } else { 1 }
        );
        for row in doc["checks"].array() {
            assert_eq!(row["value"].number(), f64::from(1 - code));
        }
    }
    dir.write(
        "bias.scs",
        "simulator lang=spectre
statistics { mismatch { vary vos dist=gauss std=0.01 } }
parameters vos=0
subckt cell (a)
V1 (a 0) vsource dc=0.7+vos type=sine sinedc=0.7 ampl=0.1 freq=1k
ends
A (a) cell
R1 (a 0) resistor r=1k
bias dc",
    );
    dir.check(&["scope", "bias.scs"], 0);
}

#[test]
fn issue_998_pass_gate_connectivity_ignores_junction_leakage_and_pin_order() {
    let dir = Fixture::new();
    for model in ["level=1 vto=0.5 kp=200u", "level=54 vth0=.4 k1=.3"] {
        for pins in ["d2 g o", "o g d2"] {
            for (drive, code) in [("1.8", 0), ("PULSE(1.8 0 2n .1n .1n 30n 80n)", 1)] {
                dir.write(
                    "gate.sp",
                    &format!(
                        "pass gate
.model nm nmos {model}
Vg g 0 {drive}
Vd d2 0 1
M1 {pins} 0 nm w=2u l=1u
C1 o 0 10f
.model sense nmos level=1 vto=0.2 kp=200u
VDD dd 0 1.8
M2 dd o 0 0 sense w=200u l=1u
.tran 0.1n 20n
.end"
                    ),
                );
                let text = dir.check(
                    &[
                        "--erc",
                        "gate.sp",
                        "--rules",
                        "dyn_highz,dyn_floatdcpath",
                        "--json",
                    ],
                    code,
                );
                if code == 1 {
                    let doc = json::parse(&text);
                    let events = doc["diagnostics"].array();
                    assert_eq!(events.len(), 2, "{text}");
                    for (event, object) in events.iter().zip(["o", "m2"]) {
                        assert_eq!(event["object"].string(), object);
                        assert!((2e-9..2.3e-9).contains(&event["t_s"].number()), "{text}");
                    }
                }
            }
        }
    }
}

#[test]
fn issue_999_si_grades_pulse_and_eye_with_a_shunt_capacitor_at_a_port() {
    let dir = Fixture::new();
    dir.write(
        "si.json",
        r#"{"schema_version":1,"channel":"ch.s2p","bit_rate_hz":1e10,
        "masks":{"pulse_peak_v":{"lower":0.8},"eye_height_v":{"lower":0.7}}}"#,
    );
    for port in ["a", "b"] {
        dir.write(
            "ch.sp",
            &format!(
                "trace and pad
R1 a b 20
C1 {port} 0 1p
P1 a 0 port=1 z0=50
P2 b 0 port=2 z0=50
.sp LIN 200 100meg 20g 0
.end"
            ),
        );
        dir.invoke(&["sp", "ch.sp", "--touchstone", "ch.s2p"], 0);
        let doc = json::parse(&dir.check(&["si", "si.json", "--json"], 0));
        let findings = doc["summary"]["findings"].array();
        assert_eq!(findings.len(), 2);
        let pulse = findings
            .iter()
            .find(|f| f["name"].string() == "pulse_peak_v")
            .unwrap();
        let bounds = pulse["interval"].array();
        let peak = (bounds[0].number() + bounds[1].number()) / 2.;
        let tau = 1e-12 * 50. * 70. / 120.;
        let expected = 100. / 120. * (1. - (-100e-12_f64 / tau).exp());
        assert!((peak - expected).abs() < 1e-6, "{peak}");
    }
}

#[test]
fn issue_1557_passing_assertion_keeps_soa_advisory() {
    let dir = Fixture::new();
    for (limit, code) in [("5", 0), ("0.9", 1)] {
        dir.write(
            "both.sp",
            &format!(
                "mixed limits
V1 in 0 AC 1 PULSE(0 1 0 1n 1n 1u 2u)
R1 in out 1k
R2 out 0 1k
.tran 10n 1u
.ac dec 1 1 10
.soa v(out) 0.1
.assert v(in) {limit}
.end"
            ),
        );
        let result = dir.invoke(&["sim", "both.sp", "--probe", "v(out)", "--json"], code);
        let doc = json::parse(std::str::from_utf8(&result.stdout).unwrap());
        let checks = doc["checks"].array();
        let soa = checks.iter().find(|c| c["kind"].string() == "soa").unwrap();
        assert_eq!(soa["status"].string(), "FAIL");
        assert!(matches!(soa["binding"], Json::False));
        dir.invoke(&["sim", "both.sp", "--soa"], 1);
        for args in [
            &["ac", "both.sp", "--probe", "v(out)"][..],
            &["op", "both.sp"],
            &["check", "--netlist", "both.sp"],
            &[
                "mc",
                "--netlist",
                "both.sp",
                "--analysis",
                "tran",
                "--runs",
                "2",
                "--probe",
                "v(out)",
            ],
        ] {
            dir.invoke(args, code);
        }
    }
}

#[test]
fn issue_1564_strict_golden_checks_the_optional_initial_bias() {
    let dir = Fixture::new();
    dir.write(
        "ramp.sp",
        "ramp
V1 a 0 PWL(0 0.5 1u 1)
R1 a b 1k
R2 b 0 1k
C1 b 0 1p
.tran 100n 1u
.save v(b)
.end",
    );
    let args = [
        "--netlist",
        "ramp.sp",
        "--golden-csv",
        "ramp.csv",
        "--max-abs-v",
        "0",
    ];
    dir.invoke(&["sim", "ramp.sp", "-o", "ramp.csv"], 0);
    dir.check(&args, 0);
    dir.invoke(&["ramp.sp", "-o", "ramp.csv"], 0);
    let csv = fs::read_to_string(dir.0.join("ramp.csv")).unwrap();
    let mut lines = csv.lines();
    let header = lines.next().unwrap();
    let initial = lines.next().unwrap();
    assert_eq!(
        initial.split(',').next().unwrap().parse::<f64>().unwrap(),
        0.
    );
    assert!(dir.check(&args, 0).contains("PASS ramp"));
    dir.write("ramp.csv", &csv.replacen(initial, "0,0.4", 1));
    dir.check(&args, 1);
    dir.write(
        "ramp.csv",
        &format!(
            "{header}\n{initial}\n{}",
            lines.skip(1).collect::<Vec<_>>().join("\n")
        ),
    );
    dir.check(&args, 5);
    // A forced prefix stop can move the adaptive mesh. Use a constant
    // divider to require exact agreement across both cold and warm runs.
    dir.write("divider.csv", "time_s,v(out)\n0,1\n1e-9,1\n2e-9,1\n");
    let cached = [
        INCREMENTAL,
        &[
            "--netlist",
            "divider.sp",
            "--golden-csv",
            "divider.csv",
            "--max-abs-v",
            "0",
            "--verify-cold",
        ],
    ]
    .concat();
    for hit in [false, true] {
        let text = dir.check(&cached, 0);
        assert!(text.contains(&format!(r#""cache_hit":{hit}"#)));
        assert!(text.contains(r#""verify_cold_0_ulp":true"#));
    }
}

#[test]
fn issue_1528_stat_scope_ignores_startup_in_both_source_views() {
    let dir = Fixture::new();
    let deck = "RC with independent bias and waveform
.param p=agauss(0,1,1)
V1 a 0 DC {1+agauss(0,.01,1)} SIN(1 .1 1k)
R1 a b '1k*(1+0.05*p)'
C1 b 0 1n ic=0.1
.op
.tran 10n 2u
.end";
    let audit = |text| {
        dir.write("rc.sp", text);
        dir.check(&["scope", "rc.sp"], 0)
    };
    let dc = audit(deck);
    assert!(dc.contains("r1") && dc.contains("v1"), "{dc}");
    assert_eq!(audit(&deck.replace("2u", "2u uic")), dc);
}
