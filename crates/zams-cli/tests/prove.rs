//! Offline command/report checks and a real two-strobe PSP103 replay.
use std::{env, fs, path::PathBuf, process::Command};

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        let id = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let root = env::temp_dir().join(format!("x6-cli-{}-{id}", std::process::id()));
        fs::create_dir_all(root.join("local/bin")).unwrap();
        fs::write(
            root.join("rc.inc"),
            "Rp p outp 1\nRn n outn 1\nCp outp 0 5f\nCn outn 0 5f\n",
        )
        .unwrap();
        fs::write(root.join("input.sp"), "Linear differential readout\nVvip p 0 1\nVvin n 0 0\n.include rc.inc\n.tran 10p 2n\n.end\n").unwrap();
        Self(root)
    }

    fn command(&self) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0).arg("prove");
        cmd
    }

    fn linear(&self) -> Command {
        let mut cmd = self.command();
        cmd.args([
            "--netlist",
            "input.sp",
            "--bits",
            "1",
            "--resolution",
            "0",
            "--expected",
            "1",
            "--population",
            "4",
            "--out-witness",
            "witness.sp",
            "--json-out",
            "report.json",
            "--osdi-dir",
            ".",
        ]);
        cmd
    }

    #[cfg(unix)]
    fn oracle(&self, script: &str) {
        use std::os::unix::fs::PermissionsExt;
        let path = self.0.join("local/bin/ngspice");
        fs::write(&path, format!("#!/bin/sh\n{script}\n")).unwrap();
        fs::set_permissions(path, fs::Permissions::from_mode(0o700)).unwrap();
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
#[cfg(unix)]
fn report_keeps_sigma_margin_independent_of_probability_publication() {
    let f = Fixture::new();
    // The stub measures the two terminal PWL voltages analytically for this
    // settled, unloaded RC fixture. The real simulator replay is tested below.
    f.oracle(
        r#"if [ "$1" = --version ]; then echo ngspice-47; exit; fi
awk '/^V_prove_/ {gsub(/\)/, "", $NF); if ($1 == "V_prove_0") p=$NF; else n=$NF}
     END {print "prove_signed_v = " p-n}' "$2""#,
    );
    for (input, qualified, beta) in [("0.601", true, 0.5), ("0.7", false, 50.)] {
        let output = f.linear().args(["--input", input]).output().unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let json = String::from_utf8(output.stdout).unwrap();
        assert!(json.starts_with(r#"{"schema_version":1,"#));
        assert_eq!(json, fs::read_to_string(f.0.join("report.json")).unwrap());
        let reported: f64 = json
            .split_once("\"beta\":")
            .unwrap()
            .1
            .split(',')
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!((reported - beta).abs() < 1e-5);
        if qualified {
            assert!(json.contains(r#""tier":"Verified""#));
            assert!(json.contains(r#""Qualified":{"mixture":{"probability":"#));
            assert!(json.contains(r#""splitting":{"probability":"#));
        } else {
            assert!(json.contains(r#""tier":"Withheld""#));
            assert!(json.contains(r#""probability":{"Withheld":"BelowFloor"}"#));
            assert!(!json.contains("\"mixture\"") && !json.contains("\"ci95\""));
        }
        assert!(json.contains(r#""white_noise_seed":null"#));
        let deck = fs::read_to_string(f.0.join("witness.sp")).unwrap();
        assert!(!deck.contains(".include"));
        assert!(deck.contains("print prove_signed_v"));
    }
    let output = f
        .linear()
        .args(["--input", "0.601", "--white-noise-seed", "42"])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let json = String::from_utf8(output.stdout).unwrap();
    assert!(
        json.contains(r#""white_noise_seed":42"#) && json.contains("SpiceTrap resistor thermal")
    );
}

#[test]
#[cfg(unix)]
fn failed_or_wrong_version_oracle_preserves_previous_artifacts() {
    let f = Fixture::new();
    for name in ["report.json", "witness.sp"] {
        fs::write(f.0.join(name), "previous").unwrap();
    }
    for (version, error) in [
        ("ngspice-42", "expected ngspice-47"),
        ("ngspice-47", "did not reproduce"),
    ] {
        f.oracle(&format!(
            "if [ \"$1\" = --version ]; then echo {version}; else echo 'prove_signed_v = 1'; fi"
        ));
        let output = f.linear().args(["--input", "0.601"]).output().unwrap();
        assert!(!output.status.success() && output.stdout.is_empty());
        assert!(String::from_utf8_lossy(&output.stderr).contains(error));
        for name in ["report.json", "witness.sp"] {
            assert_eq!(fs::read_to_string(f.0.join(name)).unwrap(), "previous");
        }
    }
}

#[test]
#[ignore = "requires KT-5 PSP103 and ngspice-47"]
fn kt5_prove_replays_the_failing_low_bit_after_the_passing_prefix() {
    let f = Fixture::new();
    let run = f
        .command()
        .args(["--demo", "--population", "2", "--out-witness", "witness.sp"])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let json = String::from_utf8(run.stdout).unwrap();
    assert!(json.contains(r#""tier":"Verified""#));
    assert!(json.contains(r#""bit":0,"offset_sigma":-"#));
    let deck = fs::read_to_string(f.0.join("witness.sp")).unwrap();
    assert!(deck.contains("meas tran prove_prefix_0") && !deck.contains(".include"));
    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    let replay = Command::new(bundle.join("local/bin/ngspice"))
        .current_dir(&f.0)
        .args(["-b", "witness.sp"])
        .output()
        .unwrap();
    assert!(replay.status.success());
    let log = String::from_utf8(replay.stdout).unwrap();
    let result: f64 = log
        .lines()
        .find_map(|l| l.strip_prefix("prove_signed_v = "))
        .unwrap()
        .trim()
        .parse()
        .unwrap();
    assert!(result < -1., "{log}");
}
