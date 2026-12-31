#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{fs, path::PathBuf, process::Command};

const DECK: &str = "Divider with a linear ramp and unit AC excitation
Vin in 0 DC 2 AC 1 PWL(0 0 4n 2)
R1 in out 1k
R2 out 0 1k
.tran 1n 4n
.dc Vin 0 2 0.5
.ac lin 3 1k 3k
.noise V(out) Vin lin 3 1k 3k
.meas tran sampled find v(out) at=2.5n
.meas dc peak max v(out)
.meas ac gain find vm(out) at=2k
.end
";

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        let dir = Self(test_dir::create("check-v2"));
        dir.write("divider.sp", DECK);
        dir
    }

    fn write(&self, file: &str, text: &str) {
        fs::write(self.0.join(file), text).unwrap();
    }

    fn reject(&self, manifest: &str) {
        self.write("invalid.json", manifest);
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["check", "--manifest", "invalid.json", "--json"])
            .current_dir(&self.0)
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(3), "{output:?}");
        let j = json::parse(std::str::from_utf8(&output.stdout).unwrap());
        assert_eq!(j["exit_code"].number(), 3.);
        assert!(!j["diagnostics"].array().is_empty());
    }

    fn check(&self, cases: &str, expected: &[&str], flags: &[&str]) -> Json {
        self.write(
            "manifest.json",
            &format!(r#"{{"cases":[{cases}],"schema_version":2}}"#),
        );
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["check", "--manifest", "manifest.json", "--json"])
            .args(flags)
            .current_dir(&self.0)
            .output()
            .unwrap();
        let failed = expected
            .iter()
            .filter(|&&s| matches!(s, "FAIL" | "INCONCLUSIVE"))
            .count();
        let exit = if expected.contains(&"FAIL") {
            1
        } else if expected.contains(&"INCONCLUSIVE") {
            5
        } else {
            0
        };
        assert_eq!(output.status.code(), Some(exit), "{output:?}");
        assert!(!output.stdout.is_empty(), "{output:?}");
        // The shared test reader has no null variant. Preserve omitted gates
        // as a distinct, non-numeric sentinel.
        let text = std::str::from_utf8(&output.stdout).unwrap();
        let report = json::parse(&text.replace(":null", r#":"null""#));
        let Json::Object(mut envelope) = report else {
            panic!("{text}")
        };
        let report = envelope.remove("summary").unwrap();
        assert_eq!(report["failed"].number(), failed as f64, "{output:?}");
        assert_eq!(
            matches!(report["passed"], Json::True),
            failed == 0 && expected.contains(&"PASS")
        );
        let results = report["cases"].array();
        assert_eq!(results.len(), expected.len());
        for (case, status) in results.iter().zip(expected) {
            assert_eq!(case["status"].string(), *status, "{output:?}");
        }
        report
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn pwl_checks_both_sets_of_knots_and_preserves_csv_digest() {
    let dir = Fixture::new();
    // The extra reference coverage is valid, including a t=0 sample absent
    // from the transient print grid. The final print interval is shorter.
    dir.write("divider.sp", &DECK.replace("1n 4n", "1.1n 4n"));
    // Rounded ngspice-47 wrdata samples for the same ramp, with an
    // additional trailing point to exercise reference coverage after tstop.
    let reference = "time_s,V(out)
0,0
8.192e-10,0.2048
1.6384e-9,0.4096
2.7384e-9,0.6846
3.3692e-9,0.8423
4e-9,1
5e-9,1
";
    dir.write("good.csv", reference);
    // Strict mode includes t=0 only if the reference asks for it. Keep
    // both strict grids and compare the published CSV digests independently.
    dir.write("strict.csv", &reference.replace("\n0,0\n", "\n"));
    dir.write("peak.csv", &reference.replace("0.6846", "0.6946"));
    dir.write("offset.csv", &reference.replace("4e-9,1", "4e-9,1.0015"));
    let result = dir.check(r#"
        {"name":"good","netlist":"divider.sp","golden_csv":"good.csv","grid_mode":"interpolate","max_abs_v":1e-10},
        {"name":"peak","netlist":"divider.sp","golden_csv":"peak.csv","grid_mode":"pwl"},
        {"name":"strict","netlist":"divider.sp","golden_csv":"strict.csv"},
        {"name":"offset","netlist":"divider.sp","golden_csv":"offset.csv","grid_mode":"pwl"},
        {"name":"tight","netlist":"divider.sp","golden_csv":"offset.csv","grid_mode":"pwl","max_abs_v":0.001},
        {"name":"initial","netlist":"divider.sp","golden_csv":"good.csv"}
    "#, &["PASS","FAIL","INCONCLUSIVE","PASS","FAIL","INCONCLUSIVE"], &["--thread-set","1,2"]);
    let cases = result["cases"].array();
    assert!(cases[0]["max_abs_error"].number() < 1e-10);
    assert!((cases[1]["max_abs_error"].number() - 0.01).abs() < 1e-10);
    let digest = |initial| {
        let run = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir.0)
            .args([
                "sim",
                "divider.sp",
                "--probe",
                "v(out)",
                "--csv-initial",
                initial,
                "-o",
                "actual.csv",
            ])
            .output()
            .unwrap();
        assert!(run.status.success(), "{run:?}");
        let csv = fs::read(dir.0.join("actual.csv")).unwrap();
        zams_api::solvpol2::digest_bytes(&csv)
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect::<String>()
    };
    let printed = digest("off");
    let with_initial = digest("on");
    assert_ne!(printed, with_initial);
    for (i, case) in cases.iter().enumerate() {
        let expected = if i == 5 { &with_initial } else { &printed };
        assert_eq!(case["csv_sha256"].string(), expected);
        assert!(matches!(case["determinism_0_ulp"], Json::True));
    }
}

#[test]
fn strict_compares_each_row_even_when_coordinates_are_one_ulp_apart() {
    let dir = Fixture::new();
    dir.write(
        "adjacent.sp",
        "Adjacent DC samples
Vin in 0 1
Vout out 0 1
.dc Vin list 1.0 1.0000000000000002
.end
",
    );
    dir.write(
        "ref.csv",
        "source_value,v(out)\n1.0,1\n1.0000000000000004,2\n",
    );
    let report = dir.check(
        r#"{"name":"adjacent","netlist":"adjacent.sp","analysis":"dc","grid_mode":"strict","golden_csv":"ref.csv"}"#,
        &["FAIL"],
        &[],
    );
    assert_eq!(report["cases"].array()[0]["max_abs_error"].number(), 1.0);
}

#[test]
fn invalid_grids_empty_overlap_and_extrapolation_are_inconclusive() {
    let dir = Fixture::new();
    let rows = [
        "",
        "0,0\n3e-9,0.75\n2e-9,0.5\n4e-9,1",
        "0,0\n2e-9,0.5\n2e-9,0.5\n4e-9,1",
        "0,0\nNaN,0.25\n4e-9,1",
        "0,0\n4e-9,1\n5e-9,inf",
        "0,NaN\n4e-9,1",
        "0,0\n4e-9,1,2",
        "0,0\n3.9e-9,0.975",
        "1.1e-9,0.275\n4e-9,1",
        "5e-9,1\n6e-9,1",
    ];
    let cases = rows.iter().enumerate().map(|(i, rows)| {
        dir.write(&format!("{i}.csv"), &format!("time_s,v(out)\n{rows}\n"));
        format!(r#"{{"name":"bad{i}","netlist":"divider.sp","grid_mode":"pwl","golden_csv":"{i}.csv"}}"#)
    }).collect::<Vec<_>>();
    dir.check(&cases.join(","), &vec!["INCONCLUSIVE"; cases.len()], &[]);
}

#[test]
fn meas_uses_solver_results_between_print_samples_and_requires_all_gates() {
    let dir = Fixture::new();
    dir.write("wrong.csv", "time_s,v(out)\n0,0\n4e-9,2\n");
    dir.check(r#"
        {"name":"limits","netlist":"divider.sp","meas":[{"name":"SAMPLED","min":0.624,"max":0.626}]},
        {"name":"low","netlist":"divider.sp","meas":[{"name":"sampled","min":0.63}]},
        {"name":"high","netlist":"divider.sp","meas":[{"name":"sampled","max":0.6}]},
        {"name":"target","netlist":"divider.sp","meas":[{"name":"sampled","target":0.63,"rel_tol":0.005,"abs_tol":0.002}]},
        {"name":"miss","netlist":"divider.sp","meas":[{"name":"sampled","target":0.63,"rel_tol":0.005}]},
        {"name":"absent","netlist":"divider.sp","meas":[{"name":"peak","min":0}]},
        {"name":"both","netlist":"divider.sp","golden_csv":"wrong.csv","grid_mode":"pwl","meas":[{"name":"sampled","min":0}]}
    "#, &["PASS","FAIL","FAIL","PASS","FAIL","INCONCLUSIVE","FAIL"], &[]);
}

#[test]
fn empty_assertions_and_missing_files_cannot_pass_even_with_determinism() {
    let dir = Fixture::new();
    let smoke = r#"{"name":"bare","netlist":"divider.sp"},{"name":"empty","netlist":"divider.sp","meas":[]}"#;
    dir.check(smoke, &["COMPLETED", "COMPLETED"], &[]);
    // Determinism itself is an assertion. It cannot satisfy a missing golden.
    dir.check(r#"
        {"name":"bare","netlist":"divider.sp"},
        {"name":"empty","netlist":"divider.sp","probe":"v(out)","meas":[]},
        {"name":"missing","netlist":"divider.sp","golden_csv":"none.csv"},
        {"name":"partial","netlist":"divider.sp","golden_csv":"none.csv","meas":[{"name":"sampled","min":0}]},
        {"name":"valid","netlist":"divider.sp","meas":[{"name":"sampled","min":0}]}
    "#, &["PASS","PASS","INCONCLUSIVE","INCONCLUSIVE","PASS"], &["--thread-set","1,2"]);
}

#[test]
fn dc_uses_source_grid_and_current_relative_limit_with_absolute_floor() {
    let dir = Fixture::new();
    dir.write("dc.csv", "source_value,v(out)\n0,0\n0.7,0.35\n2,1\n");
    dir.write(
        "mixed.csv",
        "source_value,i(vin),v(out)\n0,0,0\n2,-0.001,1\n",
    );
    let current = "source_value,i(vin)\n0,9e-10\n1,-0.000504\n2,-0.001\n";
    dir.write("current.csv", current);
    dir.write("relative.csv", &current.replace("504", "510"));
    dir.write("floor.csv", &current.replace("9e-10", "2e-9"));
    let report = dir.check(r#"
        {"name":"voltage","netlist":"divider.sp","analysis":"dc","grid_mode":"interpolate","golden_csv":"dc.csv","meas":[{"name":"peak","target":1,"abs_tol":1e-9}]},
        {"name":"mixed","netlist":"divider.sp","analysis":"dc","probe":"v(out),i(vin)","grid_mode":"pwl","golden_csv":"mixed.csv"},
        {"name":"current","netlist":"divider.sp","analysis":"dc","grid_mode":"pwl","golden_csv":"current.csv"},
        {"name":"relative","netlist":"divider.sp","analysis":"dc","grid_mode":"pwl","golden_csv":"relative.csv"},
        {"name":"floor","netlist":"divider.sp","analysis":"dc","grid_mode":"pwl","golden_csv":"floor.csv"}
    "#, &["PASS","PASS","PASS","FAIL","FAIL"], &[]);
    let mixed = &report["cases"].array()[1];
    assert_eq!(mixed["max_abs_error"].string(), "null");
    assert!(mixed["max_error_by_unit"]["A"].number() < 1e-12);
    assert!(mixed["max_error_by_unit"]["V"].number() < 1e-12);
}

#[test]
fn ac_checks_db_and_wrapped_degrees_and_accepts_native_tables() {
    let dir = Fixture::new();
    dir.write("ac.csv", "frequency_hz,real(v(out)),imag(v(out)),magnitude,phase_deg\n1000,0.5,0,0.5,0\n2000,0.5,0,0.5,0\n3000,0.5,0,0.5,0\n");
    let polar = "frequency_hz,magnitude_db,phase_deg\n1000,-6.02,359.9\n3000,-6.02,0.1\n";
    dir.write("polar.csv", polar);
    dir.check(r#"
        {"name":"native","netlist":"divider.sp","analysis":"ac","golden_csv":"ac.csv","meas":[{"name":"gain","target":0.5,"abs_tol":1e-9}]},
        {"name":"wrapped","netlist":"divider.sp","analysis":"ac","probe":"v(out)","grid_mode":"pwl","golden_csv":"polar.csv"},
        {"name":"db","netlist":"divider.sp","analysis":"ac","probe":"v(out)","grid_mode":"pwl","golden_csv":"polar.csv","max_abs_db":0.0001},
        {"name":"deg","netlist":"divider.sp","analysis":"ac","probe":"v(out)","grid_mode":"pwl","golden_csv":"polar.csv","max_abs_deg":0.01}
    "#, &["PASS","PASS","FAIL","FAIL"], &[]);
}

#[test]
fn pwl_checks_wrapped_phase_between_opposing_half_turns() {
    let dir = Fixture::new();
    dir.write("poles.sp", "two poles\nVin in 0 DC 0 AC 1\nR1 in p 1k\nC1 p 0 1u\nR2 p out 1k\nC2 out 0 1u\n.ac lin 2 0.01 10meg\n.end\n");
    // The circuit goes from -0.011 to -179.997 degrees. Endpoints
    // match within one degree but the shortest arcs go opposite ways.
    dir.write("phase.csv", "frequency_hz,phase_deg\n0.01,0\n1e7,179.9\n");
    let report = dir.check(
        r#"{"name":"knots","netlist":"poles.sp","analysis":"ac","probe":"v(out)","golden_csv":"phase.csv"},
           {"name":"arcs","netlist":"poles.sp","analysis":"ac","probe":"v(out)","grid_mode":"pwl","golden_csv":"phase.csv"}"#,
        &["PASS", "FAIL"],
        &[],
    );
    assert_eq!(
        report["cases"].array()[1]["max_error_by_unit"]["deg"].number(),
        180.
    );
}

#[test]
fn noise_uses_percent_on_tiny_psd_values() {
    let dir = Fixture::new();
    // 4 k T R with a 500 ohm Thevenin resistance at 300.15 K, rounded up.
    dir.write(
        "noise.csv",
        "frequency_hz,output_psd\n1000,8.3e-18\n3000,8.3e-18\n",
    );
    dir.check(r#"
        {"name":"noise","netlist":"divider.sp","analysis":"noise","grid_mode":"pwl","golden_csv":"noise.csv"},
        {"name":"tight","netlist":"divider.sp","analysis":"noise","grid_mode":"pwl","golden_csv":"noise.csv","max_noise_pct":0.1}
    "#, &["PASS","FAIL"], &[]);
}

#[test]
fn stepped_curves_and_meas_bounds_remain_independent_after_resume() {
    let dir = Fixture::new();
    dir.write(
        "step.sp",
        "Stepped divider
.step param level list 2 4
Vin in 0 {level}
R1 in out 1k
R2 out 0 1k
.tran 1n 3n
.meas tran reading find v(out) at=1.5n
.end
",
    );
    let reference = "level,time_s,v(out)\n2,0,1\n2,3e-9,1\n4,0,2\n4,3e-9,2\n";
    dir.write("step.csv", reference);
    dir.write("wrong.csv", &reference.replace("4,", "5,"));
    let cases = r#"
        {"name":"both","netlist":"step.sp","golden_csv":"step.csv","grid_mode":"pwl","meas":[{"name":"reading","min":0.99,"max":2.01}]},
        {"name":"second","netlist":"step.sp","golden_csv":"step.csv","grid_mode":"pwl","meas":[{"name":"reading","max":1.5}]},
        {"name":"axes","netlist":"step.sp","golden_csv":"wrong.csv","grid_mode":"pwl"}
    "#;
    let expected = ["PASS", "FAIL", "INCONCLUSIVE"];
    dir.check(cases, &expected, &[]);
    let flags = ["--incremental", "--cache-dir", "cache", "--verify-cold"];
    let report = dir.check(cases, &expected, &flags);
    assert!(matches!(
        report["cases"].array()[1]["cache_hit"],
        Json::True
    ));
    assert!(matches!(
        report["cases"].array()[1]["verify_cold_0_ulp"],
        Json::True
    ));
}

#[test]
fn v2_rejects_malformed_bounds_and_v1_rejects_v2_fields() {
    let dir = Fixture::new();
    for fields in [
        r#""min":2,"max":1"#,
        r#""target":1"#,
        r#""abs_tol":0.01"#,
        r#""max":1,"rel_tol":0.1"#,
        r#""target":1,"abs_tol":-1"#,
        r#""target":1,"abs_tol":0,"min":0"#,
        r#""min":1e999"#,
    ] {
        dir.reject(&format!(
            r#"{{"schema_version":2,"cases":[
                {{"name":"invalid","netlist":"divider.sp","meas":[{{"name":"sampled",{fields}}}]}}
            ]}}"#
        ));
    }
    dir.reject(r#"{"schema_version":1,"cases":[{"name":"legacy","netlist":"divider.sp","grid_mode":"pwl"}]}"#);
    dir.reject(r#"{"schema_version":2,"cases":[{"name":"loose","netlist":"divider.sp","golden_csv":"ref.csv","max_abs_v":0.003}]}"#);
}

#[test]
fn solver_measures_a_peak_missing_from_every_printed_sample() {
    let dir = Fixture::new();
    dir.write(
        "pulse.sp",
        "Sub-grid peak
Vin in 0 PWL(0 0 1n 0 1.4n 2 1.6n 2 2n 0 3n 0)
R1 in out 1k
R2 out 0 1k
.tran 1n 3n
.meas tran peak MAX v(out)
.end
",
    );
    dir.write("zero.csv", "time_s,v(out)\n1e-9,0\n2e-9,0\n3e-9,0\n");
    dir.check(r#"
        {"name":"peak","netlist":"pulse.sp","golden_csv":"zero.csv","meas":[{"name":"peak","target":1,"abs_tol":1e-9}]},
        {"name":"miss","netlist":"pulse.sp","golden_csv":"zero.csv","meas":[{"name":"peak","max":0.9}]}
    "#, &["PASS", "FAIL"], &[]);
}
