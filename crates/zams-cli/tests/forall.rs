use std::process::{Command, Output};

fn run(options: &[&str]) -> Output {
    run_sv("tests/forall/rounding.sv", options)
}

fn run_sv(sv: &str, options: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args([
            "forall",
            "--netlist",
            "tests/forall/rounding.sp",
            "--sv",
            sv,
            "--rail",
            "vdd",
            "--inputs",
            "pin",
            "--output",
            "cmp",
            "--threshold",
            "0.75",
            "--bits",
            "1",
        ])
        .args(options)
        .output()
        .unwrap()
}

#[test]
fn policies_can_change_digital_results_with_one_analog_history() {
    let out = run(&[]);
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "{stderr}");
    assert!(stderr.contains("analog_worlds=1"));
    assert!(stderr.contains("config_independent=false tick_independent=false independent=false"));
    let stdout = String::from_utf8(out.stdout).unwrap();
    let rows: Vec<_> = stdout.lines().skip(1).collect();
    assert_eq!(
        rows,
        [
            "0,Nearest,,1,0,0",
            "0,Floor,,1,2,0",
            "1,Nearest,,1,1,0",
            "1,Floor,,1,3,0"
        ]
    );
}

#[test]
fn exhausted_bounds_never_report_independence() {
    for options in [
        &["--por", "missing", "--por-window", "0.4,0.8"][..],
        &["--max-worlds", "0"],
        &[
            "--a2d-tick",
            "floor",
            "--window",
            "0.1,1.1",
            "--max-forks",
            "0",
        ],
    ] {
        let out = run(options);
        assert!(!out.status.success(), "{options:?}");
        assert!(!String::from_utf8(out.stderr)
            .unwrap()
            .contains("independent="));
    }
}

#[test]
fn fractional_picosecond_samples_cannot_share_an_analog_world() {
    let out = run_sv("tests/forall/sub_ps.sv", &[]);
    let message = String::from_utf8(out.stderr).unwrap();
    assert!(
        !out.status.success() && message.contains("10100 fs is off the 1 ps grid"),
        "{message}"
    );
    assert!(!message.contains("independent="));
}

#[test]
fn partial_line_before_check_preserves_failures() {
    let out = run_sv("tests/forall/partial.sv", &[]);
    let log = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "{log}");
    assert!(log.contains("failing_executions=2"), "{log}");
    assert!(log.contains(" independent=false"), "{log}");
}
