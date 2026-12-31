#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, path::PathBuf, process::Command};

const DECK: &str = "500 uA divider
Vin in 0 DC 1 AC 1
R1 in out 1k
R2 out 0 1k
.tran 1n 2n
.ac lin 2 1k 2k
.noise V(out) Vin lin 2 1k 2k
.end
";
const DIRECT: &[&str] = &["--netlist", "divider.sp"];
const GOLDEN: &[&str] = &["--netlist", "divider.sp", "--golden-csv", "ref.csv"];
const MANIFEST: &[&str] = &["--manifest", "cases.json"];

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        let dir = Self(test_dir::create("check-ux"));
        dir.write("divider.sp", DECK);
        dir
    }

    fn write(&self, file: &str, text: &str) {
        fs::write(self.0.join(file), text).unwrap();
    }

    fn check(&self, args: &[&str], exit: i32) -> String {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .arg("check")
            .args(args)
            .current_dir(&self.0)
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(exit), "{args:?} {output:?}");
        if matches!(exit, 2 | 3) {
            assert!(output.stdout.is_empty(), "{output:?}");
            return String::from_utf8(output.stderr).unwrap();
        }
        String::from_utf8(output.stdout).unwrap()
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn issue_1552_manifest_grades_each_rebuilt_dc_curve_once() {
    let dir = Fixture::new();
    dir.write(
        "cases.json",
        r#"{"schema_version":2,"cases":[{"name":"span","netlist":"divider.sp",
        "analysis":"dc","probe":"v(a)","meas":[{"name":"span","min":0.99,"max":1.01}]}]}"#,
    );
    for sweep in ["temp 0 100 25", "R1 1k 2k 250"] {
        let deck = format!(
            "* span\n.param drive=1m\nI1 0 a {{drive}}\nR1 a 0 1k tc1=0.01\n.dc {sweep}\n.meas dc span pp v(a)\n.end"
        );
        dir.write("divider.sp", &deck);
        assert!(dir.check(MANIFEST, 0).starts_with("PASS span"));
        // The second outer step doubles the span and must still be graded.
        dir.write(
            "divider.sp",
            &deck.replace(".end", ".step param drive list 1m 2m\n.end"),
        );
        assert!(dir.check(MANIFEST, 1).starts_with("FAIL span"));
    }
}

#[test]
fn dc_golden_round_trips_named_sweeps_and_stepped_operating_points() {
    let dir = Fixture::new();
    let deck = include_str!("../../../../tests/fixtures/issues/0867/divider.sp");
    let args = [GOLDEN, &["--analysis", "dc"]].concat();
    for (sweep, axes) in [
        (".dc temp 0 100 50", "temp,"),
        (".dc R1 1k 3k 1k", "r1,"),
        (".dc R1 1k 3k 1k V1 0 1 1", "v1,r1,"),
        (".step temp 0 100 50\n.op", "temp,"),
        (".step R1 1k 3k 1k\n.op", "r1,"),
        (".dc V1 0 1 0.5", "source_value,"),
        (".op", ""),
    ] {
        dir.write("divider.sp", &deck.replace(".dc temp 0 100 50", sweep));
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .arg("dc")
            .args(DIRECT)
            .args(["--probe", "v(out)"])
            .current_dir(&dir.0)
            .output()
            .unwrap();
        assert!(output.status.success(), "{sweep} {output:?}");
        let csv = String::from_utf8(output.stdout).unwrap();
        assert_eq!(csv.lines().next().unwrap(), format!("{axes}v(out)"));
        dir.write("ref.csv", &csv);
        for flags in [&[][..], &["--probe", "v(out)"], &["--grid-mode", "pwl"]] {
            let text = dir.check(&[&args[..], flags].concat(), 0);
            assert!(
                text.starts_with("PASS divider max_abs_error=0e0V"),
                "{sweep} {text}"
            );
        }
        if axes == "v1,r1," {
            dir.write("ref.csv", &csv.replace("r1,", "r2,"));
            dir.check(&args, 5);
            dir.write("ref.csv", &csv.replace("\n1,1000,", "\n2,1000,"));
            dir.check(&args, 5);
        } else if axes.is_empty() {
            dir.write("ref.csv", &format!("#op,{csv}"));
            dir.check(&args, 5);
        }
    }
}

#[test]
fn half_milliamp_against_zero_fails_in_both_modes() {
    let dir = Fixture::new();
    dir.write("ref.csv", "time_s,I(Vin)\n1e-9,0\n2e-9,0\n");
    dir.write(
        "cases.json",
        r#"{"schema_version":2,"cases":[
        {"name":"divider","netlist":"divider.sp","golden_csv":"ref.csv"}
    ]}"#,
    );
    for args in [GOLDEN, MANIFEST] {
        let text = dir.check(args, 1);
        assert!(text.starts_with("FAIL divider "), "{text}");
        let amps = text
            .split_once("max_abs_error=")
            .unwrap()
            .1
            .split_once('A')
            .unwrap()
            .0
            .parse::<f64>()
            .unwrap();
        assert!((amps - 500e-6).abs() < 1e-12, "{text}");
    }
}

#[test]
fn smoke_is_completed_and_digest_comparison_is_an_assertion() {
    let dir = Fixture::new();
    let text = dir.check(DIRECT, 0);
    assert!(text.starts_with("COMPLETED divider "), "{text}");
    assert!(!text.contains("PASS"), "{text}");
    let json = dir.check(&[DIRECT, &["--threads", "2", "--json"]].concat(), 0);
    assert!(json.contains(r#""status":"COMPLETED""#), "{json}");
    assert!(json.contains(r#""passed":false"#), "{json}");
    let text = dir.check(&[DIRECT, &["--determinism-threads", "1,2"]].concat(), 0);
    assert!(
        text.starts_with("PASS divider ") && text.contains("0 ULP=true"),
        "{text}"
    );
}

#[test]
fn mixed_golden_passes_and_explicit_caps_only_tighten_their_own_units() {
    let dir = Fixture::new();
    dir.write(
        "ref.csv",
        "time_s,v(out),i(vin)\n1e-9,0.5015,-0.000504\n2e-9,0.5,-0.0005\n",
    );
    let text = dir.check(GOLDEN, 0);
    assert!(text.starts_with("PASS divider "), "{text}");
    for cap in [["--max-abs-v", "0.001"], ["--max-abs-a", "1e-6"]] {
        let text = dir.check(&[GOLDEN, &cap].concat(), 1);
        assert!(text.starts_with("FAIL divider "), "{text}");
    }
    dir.check(&[GOLDEN, &["--max-abs-v", "0.003"]].concat(), 2);
}

#[test]
fn unresolved_measurement_and_uncovered_grid_are_inconclusive() {
    let dir = Fixture::new();
    dir.write(
        "cases.json",
        r#"{"schema_version":2,"cases":[
        {"name":"divider","netlist":"divider.sp","meas":[{"name":"missing","min":0}]}
    ]}"#,
    );
    assert!(dir.check(MANIFEST, 5).starts_with("INCONCLUSIVE divider"));
    dir.write("ref.csv", "time_s,v(out)\n1e-9,0.5\n");
    assert!(dir.check(GOLDEN, 5).starts_with("INCONCLUSIVE divider"));
    dir.write(
        "divider.sp",
        &DECK.replace(".end", ".meas tran late find v(out) at=4n\n.end"),
    );
    assert!(dir.check(DIRECT, 5).starts_with("INCONCLUSIVE divider"));
}

#[test]
fn v1_requires_an_explicit_migration_before_running() {
    let dir = Fixture::new();
    dir.write(
        "cases.json",
        r#"{"cases":[{"name":"legacy","netlist":"divider.sp"}],"schema_version":1}"#,
    );
    let message = dir.check(MANIFEST, 3);
    assert!(
        message.contains("v1")
            && message.contains("migrate")
            && message.contains("schema_version 2"),
        "{message}"
    );
    assert!(!message.contains("sim tstop="), "{message}");
}

#[test]
fn direct_ac_and_noise_use_db_wrapped_degrees_and_percent() {
    let dir = Fixture::new();
    let ac = [GOLDEN, &["--analysis", "ac", "--probe", "v(out)"]].concat();
    let polar = "frequency_hz,magnitude_db,phase_deg\n1000,-6.02,359.9\n2000,-6.02,0\n";
    dir.write("ref.csv", polar);
    assert!(dir.check(&ac, 0).starts_with("PASS divider"));
    for bad in [
        polar.replace("359.9", "358"),
        polar.replace("-6.02", "-6.2"),
    ] {
        dir.write("ref.csv", &bad);
        assert!(dir.check(&ac, 1).starts_with("FAIL divider"));
    }
    let noise = [GOLDEN, &["--analysis", "noise"]].concat();
    let psd = "frequency_hz,output_psd\n1000,8.3e-18\n2000,8.3e-18\n";
    dir.write("ref.csv", psd);
    assert!(dir.check(&noise, 0).starts_with("PASS divider"));
    dir.write("ref.csv", &psd.replace("8.3", "8.5"));
    assert!(dir.check(&noise, 1).starts_with("FAIL divider"));
}
