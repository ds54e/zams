//! Offline validation and the release acceptance gate with the archived KT5 native model.
use std::{fs, process::Command};

#[test]
#[ignore = "requires the KT5 OSDI bundle and 2,000 ngspice-47 transients"]
fn kt5_sar_witness_and_monte_carlo() {
    let bundle = zams_cli::env_compat::osdi_dir(None)
        .unwrap()
        .canonicalize()
        .unwrap();
    let scratch = test_dir::create("x2-kt5");
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&scratch)
        .arg("margin")
        .arg("--netlist")
        .arg(bundle.join("oracle/kt5/kt5_psp103_comp_dac.sp"))
        .args([
            "--vdiff",
            "xafe.xcomp.qp,xafe.xcomp.qn",
            "--strobe",
            "17.59e-9",
            "--sigma-delvto",
            "0.0002",
            "--sigma-factuo",
            "0.001",
            "--out-witness",
            "witness.sp",
            "--mc-2000",
            "--workers",
            "16",
        ])
        .output()
        .unwrap();
    let report = String::from_utf8(output.stdout).unwrap();
    println!("{report}");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(report.contains("parameters=122 "));
    assert!(report.contains("mc_runs=2000 "));
    let iterations: usize = report
        .split_whitespace()
        .find_map(|s| s.strip_prefix("hl_rf_iterations="))
        .unwrap()
        .parse()
        .unwrap();
    assert!((1..=15).contains(&iterations));

    // Independently read the settled top-level comparator bit after the
    // continuous predecision margin used by HL-RF and by the MC interval.
    let w = fs::read_to_string(scratch.join("witness.sp")).unwrap();
    assert!(!w.contains(".include"));
    assert_eq!(w.lines().filter(|s| s.starts_with("n.")).count(), 61);
    let body = w.split_once("set numdgt").unwrap().0;
    for (scale, expected) in [(0., 1.), (0.95, 1.), (1., -1.), (1.05, -1.)] {
        let mut deck = body.replace(
            ".param margin_scale=1\n",
            &format!(".param margin_scale={scale}\n"),
        );
        deck.push_str("tran 20p 18.8n 0 20p\nif abs(time[length(time)-1]-18.8n)<1e-18\nlet diff = v(cmp_out)-v(cmp_outn)\nlet settled = diff[length(time)-1]\nprint settled\nend\nquit\n.endc\n.end\n");
        fs::write(scratch.join("settled.sp"), deck).unwrap();
        let run = Command::new(zams_cli::env_compat::bundled_ngspice(&bundle))
            .current_dir(&scratch)
            .args(["-b", "settled.sp"])
            .output()
            .unwrap();
        assert!(run.status.success());
        let log = String::from_utf8(run.stdout).unwrap();
        let value: f64 = log
            .lines()
            .find_map(|s| s.strip_prefix("settled = "))
            .unwrap()
            .parse()
            .unwrap();
        println!("{scale:.2}x settled comparator {value:.9} V");
        assert!(value * expected > 1.1, "{scale}x comparator {value:e} V");
    }
    fs::remove_dir_all(scratch).unwrap();
}

#[path = "support/test_dir.rs"]
mod test_dir;

#[test]
fn margin_checks_axis_identity_before_writing_over_an_include() {
    let dir = test_dir::create("zams-margin");
    let include = "R1 out 0 1k\n";
    fs::write(dir.join("load.inc"), include).unwrap();
    fs::write(
        dir.join("input.sp"),
        "Load\nV1 out 0 1\n.include load.inc\n.tran 1p 2n\n.end\n",
    )
    .unwrap();

    // Different scopes are valid and reach the witness path check.
    for (second, expected) in [
        ("VTH0:MODEL=0.02", "duplicate --axis"),
        ("vth0=0.02", "witness would overwrite a simulation input"),
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([
                "margin",
                "--netlist",
                "input.sp",
                "--vdiff",
                "out,0",
                "--strobe",
                "1e-9",
                "--out-witness",
                "./load.inc",
                "--axis",
                "vth0:model=0.01",
                "--axis",
                second,
            ])
            .output()
            .unwrap();
        let log = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && log.contains(expected),
            "{second}: {log}"
        );
        assert_eq!(fs::read_to_string(dir.join("load.inc")).unwrap(), include);
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn margin_reports_the_first_unmatched_axis_consistently_across_workers() {
    let dir = test_dir::create("zams margin");
    let deck = dir.join("input deck");
    fs::create_dir(&deck).unwrap();
    fs::write(deck.join("load.inc"), "R1 out 0 1k\n").unwrap();
    fs::write(
        deck.join("input.sp"),
        "Load\nV1 out 0 1\n.include load.inc\n.tran 1p 2n\n.end\n",
    )
    .unwrap();
    let witness = dir.join("previous witness.sp");
    fs::write(&witness, "previous").unwrap();

    let diagnostic = |workers: &str| {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([
                "margin",
                "--netlist",
                "input deck/input.sp",
                "--vdiff",
                "out,0",
                "--strobe",
                "1e-9",
                "--out-witness",
                "previous witness.sp",
                "--axis",
                "VTH0:MODEL=0.01",
                "--axis",
                "u0:model=0.001",
                "--workers",
                workers,
            ])
            .output()
            .unwrap();
        assert!(
            !output.status.success() && output.stdout.is_empty(),
            "{output:?}"
        );
        let error = String::from_utf8(output.stderr).unwrap();
        assert!(
            error.contains("parameter vth0 in the OSDI devices"),
            "{error}"
        );
        assert_eq!(fs::read_to_string(&witness).unwrap(), "previous");
        error
    };
    assert_eq!(diagnostic("1"), diagnostic("4"));
    fs::remove_dir_all(dir).unwrap();
}
