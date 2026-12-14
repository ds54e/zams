use std::process::{Command, Output};

fn run(options: &[&str]) -> Output {
    run_sv("tests/forall/rounding.sv", options)
}

fn run_sv(sv: &str, options: &[&str]) -> Output {
    forall(sv).args(options).output().unwrap()
}

fn forall(sv: &str) -> Command {
    with_inputs(sv, "pin")
}

fn with_inputs(sv: &str, inputs: &str) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(env!("CARGO_MANIFEST_DIR")).args([
        "forall",
        "--netlist",
        "tests/forall/rounding.sp",
        "--sv",
        sv,
        "--rail",
        "vdd",
        "--inputs",
        inputs,
        "--output",
        "cmp",
        "--threshold",
        "0.75",
        "--bits",
        "1",
    ]);
    cmd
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

#[test]
fn input_list_trims_whitespace_around_each_node() {
    let simulate = |inputs| {
        let out = with_inputs("tests/forall/rounding.sv", inputs)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        out.stdout
    };
    assert_eq!(simulate(" pin , aux "), simulate("pin,aux"));
}

#[test]
fn independent_mask_accepts_one_optional_hex_prefix() {
    let expected = run(&["--independent-mask", "1"]);
    assert!(expected.status.success());
    for mask in ["0X1", "0x1"] {
        let out = run(&["--independent-mask", mask]);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(out.stdout, expected.stdout);
    }
    for mask in ["0x0x1", "0X0x1", "0x0X1"] {
        let out = run(&["--independent-mask", mask]);
        assert!(!out.status.success() && out.stdout.is_empty(), "{mask}");
    }
}

#[test]
fn por_cannot_reuse_an_input_output_or_rail() {
    for node in ["pin", "CMP", "VDD", "v(PIN)", "V(cmp,0)", "V(vdd,por)"] {
        let out = run(&["--por", node, "--por-window", "0.4,0.8"]);
        assert!(!out.status.success() && out.stdout.is_empty(), "{node}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("duplicate boundary"),
            "{out:?}"
        );
    }
}

#[test]
fn por_voltage_node_is_case_insensitive() {
    let simulate = |node| {
        let out = run(&["--por", node, "--por-window", "0.4,0.8"]);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        out.stdout
    };
    assert_eq!(simulate("POR"), simulate("por"));
}

#[test]
fn a_check_after_the_transient_cannot_certify_independence() {
    assert_late_check(run_sv("tests/forall/late_check.sv", &[]), 21);
}

#[test]
fn default_icarus_rejects_a_late_check_after_result() {
    let out = forall("tests/forall/late_check.sv")
        .env_remove("XEZIM_BIN")
        .env_remove("ZAMS_REQUIRE_XEZIM")
        .env_remove("ZAMS_SV_BACKEND")
        .env_remove("ZAMS_SV_BIN")
        .output()
        .unwrap();
    assert_late_check(out, 21);
}

#[test]
fn a_check_beyond_the_next_nanosecond_cannot_be_truncated() {
    assert_late_check(run_sv("tests/forall/delayed_check.sv", &[]), 2000);
}

fn assert_late_check(out: Output, at: u64) {
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && !err.contains("independent="),
        "{err}"
    );
    assert!(
        err.contains(&format!("pins.check at {at} ps exceeds .tran stop 20 ps")),
        "{err}"
    );
}

#[test]
fn dotted_boundary_and_por_names_share_the_same_physical_world() {
    let simulate = |pad, output, por| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(env!("CARGO_MANIFEST_DIR"))
            .args([
                "forall",
                "--netlist",
                "tests/forall/dotted.sp",
                "--sv",
                "tests/forall/rounding.sv",
                "--rail",
                "vdd",
                "--inputs",
                pad,
                "--output",
                output,
                "--threshold",
                "0.75",
                "--bits",
                "1",
                "--por",
                por,
                "--por-window",
                "0.4,0.8",
            ])
            .output()
            .unwrap()
    };
    let reference = run(&[]);
    assert!(reference.status.success());
    for out in [
        simulate("x.1.p.in", "x.1.c.mp", "x.1.p.or"),
        simulate("x%2e1.p%2ein", "x%2e1.c%2emp", "x%2e1.p%2eor"),
    ] {
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(out.stdout, reference.stdout);
        assert!(String::from_utf8_lossy(&out.stderr).contains("analog_worlds=1"));
    }
    let bad = simulate("x.1.c.mp", "x%2e1.c%2emp", "x.1.p.or");
    assert!(!bad.status.success() && bad.stdout.is_empty());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("duplicate boundary"));
    let bad = simulate("x.1.p.in", "x.1.c.mp", "x%2e1.p%2ein");
    assert!(!bad.status.success() && bad.stdout.is_empty());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("duplicate boundary"));
}

#[test]
fn por_voltage_expressions_sample_a_moving_reference() {
    let sample = |por| {
        run_sv(
            "tests/forall/por.sv",
            &["--por", por, "--por-window", "0.4,0.8"],
        )
    };
    for (por, expected) in [("V(POR)", 3), ("v(por,0)", 3), ("V(por, CMP)", 2)] {
        let out = sample(por);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let csv = String::from_utf8(out.stdout).unwrap();
        assert_eq!(csv.lines().count(), 5);
        for line in csv.lines().skip(1) {
            assert!(line.ends_with(&format!(",{expected},0")), "{line}");
        }
    }
    for invalid in [
        "V(por,)",
        "v(por,por)",
        "v(por,missing)",
        "v(por,cmp,0)",
        "i(por)",
    ] {
        let out = sample(invalid);
        assert!(!out.status.success() && out.stdout.is_empty(), "{invalid}");
    }
}
