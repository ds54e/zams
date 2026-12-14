//! KT5 reliability sizing through both public command names.
use std::{env, fs, process::Command};

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_zams"))
}

#[test]
fn sizing_diagnostic_identifies_the_required_devices() {
    let run = cli()
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args([
            "dbeta",
            "--osdi-dir",
            ".",
            "--netlist",
            "tests/analysis/multiverse_rc.sp",
        ])
        .output()
        .unwrap();
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("expected 61 PSP103 instances, found 0"));
}

#[test]
fn commands_share_help_and_enforce_the_sqp_budget() {
    for name in ["dbeta", "synthesize"] {
        let help = cli().args([name, "--help"]).output().unwrap();
        assert!(help.status.success());
        assert!(String::from_utf8(help.stdout)
            .unwrap()
            .contains("--mc-2000"));
        for limit in ["0", "51"] {
            let run = cli().args([name, "--max-steps", limit]).output().unwrap();
            assert!(!run.status.success());
            assert!(String::from_utf8(run.stderr).unwrap().contains("1..=50"));
        }
    }
}

#[test]
#[ignore = "requires third_party/osdi, the KT5 deck and 2,000 ngspice-47 transients in release mode"]
fn four_decision_sar_blind_holdout() {
    let out = env::temp_dir().join(format!("h2-sized-{}.sp", std::process::id()));
    let run = cli()
        .args([
            "synthesize",
            "--mc-2000",
            "--mc-seed",
            "314159",
            "--out-netlist",
        ])
        .arg(&out)
        .output()
        .unwrap();
    let stdout = String::from_utf8(run.stdout).unwrap();
    assert!(
        run.status.success(),
        "{stdout}\n{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let field = |key: &str| -> f64 {
        stdout
            .split_whitespace()
            .find_map(|s| s.strip_prefix(key))
            .unwrap()
            .parse()
            .unwrap()
    };
    assert!((1.5..=2.5).contains(&field("initial_beta=")));
    assert!(field("final_beta=") >= 4.);
    assert!(field("sqp_steps=") <= 50.);
    assert!(stdout.contains("mc_runs=2000 failed_dies=0"));
    assert!(field("worst_mc_margin_beta=") >= 4.);
    let deck = fs::read_to_string(&out).unwrap();
    assert_eq!(deck.lines().filter(|s| s.starts_with("n.")).count(), 61);
    assert!(deck.contains("meas tran settled3"));
    fs::remove_file(out).unwrap();
}
