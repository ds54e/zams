//! Offline command/report checks and a real two-strobe PSP103 replay.
use std::{fs, path::PathBuf, process::Command};

#[cfg(unix)]
#[path = "support/executable.rs"]
mod executable;

#[path = "support/test_dir.rs"]
mod test_dir;

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        let root = test_dir::create("zams prove");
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

    #[cfg(unix)]
    fn linear(&self) -> Command {
        self.linear_at_resolution("0")
    }

    #[cfg(unix)]
    fn linear_at_resolution(&self, resolution: &str) -> Command {
        self.linear_with_expected(resolution, "1")
    }

    #[cfg(unix)]
    fn linear_with_expected(&self, resolution: &str, expected: &str) -> Command {
        let mut cmd = self.command();
        cmd.args([
            "--netlist",
            "input.sp",
            "--bits",
            "1",
            "--resolution",
            resolution,
            "--expected",
            expected,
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
        let path = self.0.join("local/bin/ngspice");
        executable::write(&path, &format!("#!/bin/sh\n{script}\n")).unwrap();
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
}

#[cfg(unix)]
#[test]
fn seeded_prove_reproduces_the_report_and_witness_byte_for_byte() {
    let f = settled_readout();
    let seeded_run = || {
        let output = f
            .linear()
            .args([
                "--input",
                "0.601",
                "--seed",
                "917",
                "--white-noise-seed",
                "42",
            ])
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, fs::read(f.0.join("report.json")).unwrap());
        (output.stdout, fs::read(f.0.join("witness.sp")).unwrap())
    };
    let first = seeded_run();
    fs::write(f.0.join("report.json"), "stale report").unwrap();
    fs::write(f.0.join("witness.sp"), "stale witness").unwrap();
    assert_eq!(seeded_run(), first);
    let json = String::from_utf8(first.0).unwrap();
    assert!(json.contains(r#""seed":917,"#));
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
    let replay = Command::new(zams_cli::env_compat::bundled_ngspice(&bundle))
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

#[cfg(unix)]
#[test]
fn library_replay_drives_dotted_pins_and_reads_the_selected_instance() {
    let f = Fixture::new();
    fs::write(
        f.0.join("pair.lib"),
        ".lib unused\nVwrong missing 0 7\n.endl\n.lib tt
.subckt pair a b
Rp a o.p 1
Rn b o.n 1
Cp o.p 0 5f
Cn o.n 0 5f
.ends
.endl tt",
    )
    .unwrap();
    fs::write(
        f.0.join("input.sp"),
        "Differential\n.lib pair.lib tt
V.inp i.p 0 1
V.inn i.n 0 0
X.1 i.p i.n pair
.tran 10p 2n
.end",
    )
    .unwrap();
    f.oracle(
        r#"if [ "$1" = --version ]; then echo ngspice-47; exit; fi
awk '/^V_prove_/ {gsub(/\)/, "", $NF); if ($1 == "V_prove_0") p=$NF; else n=$NF}
     END {print "prove_signed_v = " p-n}' "$2""#,
    );
    let run = |pair| {
        f.linear()
            .args([
                "--sources",
                "V.inp,V.inn",
                "--vdiff",
                pair,
                "--input",
                "601m",
            ])
            .output()
            .unwrap()
    };
    let mut previous = None;
    for pair in ["x.1.o.p,x.1.o.n", "x%2e1.o%2ep,x%2e1.o%2en"] {
        let out = run(pair);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let witness = fs::read_to_string(f.0.join("witness.sp")).unwrap();
        assert!(witness.contains("R_prove_0 prove_drive_p i.p 1e3"));
        assert!(witness.contains(r#"let prove_diff = v("x.1.o.p") - v("x.1.o.n")"#));
        for leaked in [".lib", "Vwrong", "V.inp", "%2e"] {
            assert!(!witness.contains(leaked), "{witness}");
        }
        if let Some(ref expected) = previous {
            assert_eq!(&witness, expected);
        }
        previous = Some(witness);
    }
    let bad = run("x.1.o.p,x%2e1.o%2ep");
    assert!(!bad.status.success() && bad.stdout.is_empty());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("distinct comparator outputs"));
    assert_eq!(
        fs::read_to_string(f.0.join("witness.sp")).unwrap(),
        previous.unwrap()
    );
}

#[cfg(unix)]
fn settled_readout() -> Fixture {
    let f = Fixture::new();
    // The matched, unloaded branches have settled by each strobe. Read the
    // final PWL levels and apply the witness's own expected-bit polarity.
    f.oracle(
        r#"if [ "$1" = --version ]; then echo ngspice-47; exit; fi
awk '/^V_prove_/ {gsub(/\)/, "", $NF); if ($1 == "V_prove_0") p=$NF; else n=$NF}
     /^let prove_signed_v/ {sign=$4}
     END {print "prove_signed_v = " sign*(p-n)}' "$2""#,
    );
    f
}

#[cfg(unix)]
#[test]
fn zero_sigma_certifies_only_a_replayed_nominal_failure() {
    let f = settled_readout();
    let run = |input| {
        f.linear()
            .args(["--sigma", "0", "--input", input])
            .output()
            .unwrap()
    };
    let out = run("0.599");
    assert!(out.status.success(), "{out:?}");
    let json = String::from_utf8(out.stdout).unwrap();
    assert!(json.contains(r#""nominal_failure_verified":true"#));
    assert!(json.contains(r#""beta_bracket":[0e0,0e0]"#));
    assert!(json.contains(r#""tier":"Verified""#));
    assert!(json.contains(r#""probability":{"Exact":1}"#));
    assert!(json.contains(r#""offset_sigma":0e0"#));
    let witness = fs::read_to_string(f.0.join("witness.sp")).unwrap();
    let pass = run("0.601");
    assert!(!pass.status.success() && pass.stdout.is_empty());
    assert!(String::from_utf8_lossy(&pass.stderr).contains("no counterexample"));
    f.oracle(
        r#"if [ "$1" = --version ]; then echo ngspice-47; else echo 'prove_signed_v = 1'; fi"#,
    );
    let rejected = run("0.599");
    assert!(!rejected.status.success() && rejected.stdout.is_empty());
    assert_eq!(fs::read_to_string(f.0.join("witness.sp")).unwrap(), witness);
    assert_eq!(fs::read_to_string(f.0.join("report.json")).unwrap(), json);
}

#[cfg(unix)]
#[test]
fn unresolved_nominal_strobes_must_agree_on_polarity() {
    let f = Fixture::new();
    let run = |volts, sigma| {
        f.oracle(&format!(
            r#"if [ "$1" = --version ]; then echo ngspice-47; else echo 'prove_signed_v = {volts}'; fi"#
        ));
        f.linear_at_resolution("0.06")
            .args(["--input", "0.65", "--sigma", sigma])
            .output()
            .unwrap()
    };
    for sigma in ["0", "0.002"] {
        let rejected = run(-0.04, sigma);
        assert!(!rejected.status.success() && rejected.stdout.is_empty());
        assert!(String::from_utf8_lossy(&rejected.stderr).contains("polarity"));
        assert!(!f.0.join("witness.sp").exists() && !f.0.join("report.json").exists());
    }
    let accepted = run(0.04, "0");
    assert!(accepted.status.success(), "{accepted:?}");
    assert!(String::from_utf8_lossy(&accepted.stdout).contains(r#""Exact":1"#));
}

#[cfg(unix)]
#[test]
fn expected_low_nominal_tie_must_agree_on_raw_polarity() {
    let f = Fixture::new();
    let run = |volts| {
        f.oracle(&format!(
            r#"if [ "$1" = --version ]; then echo ngspice-47; else echo 'prove_signed_v = {volts}'; fi"#
        ));
        f.linear_with_expected("0.06", "0")
            .args(["--input", "0.6", "--sigma", "0"])
            .output()
            .unwrap()
    };
    let rejected = run(-0.04);
    assert!(!rejected.status.success() && rejected.stdout.is_empty());
    let stderr = String::from_utf8_lossy(&rejected.stderr);
    assert!(
        stderr.contains("polarity") && stderr.contains("Zams"),
        "{stderr}"
    );
    assert!(!f.0.join("witness.sp").exists() && !f.0.join("report.json").exists());
    let accepted = run(0.04);
    assert!(accepted.status.success(), "{accepted:?}");
    assert!(String::from_utf8_lossy(&accepted.stdout).contains(r#""Exact":1"#));
}

#[cfg(unix)]
#[test]
fn nominal_failure_does_not_imply_exact_probability_under_noise() {
    let f = settled_readout();
    for args in [
        &["--input", "0.599"][..],
        &["--input", "0.5"],
        &["--input", "0.5", "--sigma", "0", "--white-noise-seed", "42"],
    ] {
        let out = f.linear().args(args).output().unwrap();
        assert!(out.status.success(), "{out:?}");
        let json = String::from_utf8(out.stdout).unwrap();
        assert!(json.contains(r#""nominal_failure_verified":true"#));
        assert!(!json.contains(r#""Exact""#));
        if args[1] == "0.599" {
            assert!(json.contains(r#""Qualified""#), "{json}");
        }
    }
}

#[cfg(unix)]
#[test]
fn multi_bit_proposal_shifts_the_late_aperture_of_the_sensitive_bit() {
    let f = settled_readout();
    let out = f
        .command()
        .args([
            "--netlist",
            "input.sp",
            "--bits",
            "4",
            "--input",
            "0.751",
            "--resolution",
            "0",
            "--population",
            "4",
            "--out-witness",
            "witness.sp",
            "--osdi-dir",
            ".",
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    let json = String::from_utf8(out.stdout).unwrap();
    // Code 1010, with the third trial just 0.5 sigma above 0.75 V.
    assert!(json.contains(r#""expected_code":10"#));
    assert!(json.contains(r#""bit":1,"offset_sigma":-"#));
    assert!(json.contains(r#""aperture_bit":1,"strobe_s":7.5e-9"#));
    assert!(json.contains(r#""tier":"Verified""#), "{json}");
    let witness = fs::read_to_string(f.0.join("witness.sp")).unwrap();
    assert_eq!(witness.matches("meas tran prove_prefix_").count(), 2);
    let drive = witness
        .lines()
        .find(|line| line.starts_with("V_prove_0 "))
        .unwrap();
    let points: Vec<f64> = drive
        .split_once("PWL(")
        .unwrap()
        .1
        .trim_end_matches(')')
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    let last = &points[points.len() - 4..];
    assert!((last[0] - 6.18e-9).abs() < 1e-22 && (last[2] - 6.19e-9).abs() < 1e-22);
    assert!(last[1] > 0.6 && last[3] < 0.6);
}

#[test]
fn prove_rejects_report_aliases_of_includes_and_witnesses_before_replay() {
    let fixture = Fixture::new();
    let include = fixture.0.join("rc.inc");
    let original = fs::read(&include).unwrap();
    let witness = fixture.0.join("witness.sp");
    fs::write(&witness, "previous witness").unwrap();

    for report in ["./rc.inc", "local/../witness.sp"] {
        let output = fixture
            .command()
            .args([
                "--netlist",
                "input.sp",
                "--out-witness",
                "witness.sp",
                "--json-out",
                report,
                "--osdi-dir",
                ".",
            ])
            .output()
            .unwrap();
        let log = String::from_utf8_lossy(&output.stderr);
        assert!(!output.status.success(), "{report}: {log}");
        assert!(
            log.contains("invalid or overlapping output path"),
            "{report}: {log}"
        );
        assert_eq!(fs::read(&include).unwrap(), original);
        assert_eq!(fs::read_to_string(&witness).unwrap(), "previous witness");
    }
}
