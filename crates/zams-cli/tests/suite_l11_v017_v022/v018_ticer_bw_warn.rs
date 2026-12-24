// SPDX-License-Identifier: Apache-2.0
#![forbid(unsafe_code)]
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    process::{Command, Output},
};

const RC: &str = "R1 in x 1
C1 x 0 1f
R2 x out 10
C2 out 0 1p";

fn run(body: &str, flags: &[&str]) -> Output {
    let dir = test_dir::create("ticer-bw");
    let deck = format!("edge bandwidth\n{body}\n.tran 1p 50p\n.end\n");
    fs::write(dir.join("rc.sp"), deck).unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(["sim", "rc.sp", "--probe", "v(out)"])
        .args(flags)
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    run
}

fn simulate_deck(body: &str, flags: &[&str]) -> String {
    let run = run(body, flags);
    let log = String::from_utf8(run.stderr).unwrap();
    assert!(run.status.success(), "{log}");
    let csv = String::from_utf8(run.stdout).unwrap();
    assert!(csv.contains("v(out)") && !csv.contains("warning"), "{csv}");
    log
}

fn simulate(sources: &str, flags: &[&str]) -> String {
    simulate_deck(&format!("{sources}\n{RC}"), flags)
}

#[test]
fn fastest_edge_across_sources_and_sweep_warns_once() {
    let sources = ".param tf=2p
.step param tf list 2p 1p
V1 in 0 pulse(0 1 0 10p {tf} 12p 50p)
I1 out 0 pwl(0 0 3p 1u)";
    let log = simulate(
        sources,
        &["--rc-fmax", "1G", "--condense", "on", "--verbose"],
    );
    assert_eq!(log.matches("TICER fmax").count(), 1, "{log}");
    let (first, _) = log.split_once("sim tstop=").unwrap();
    assert!(first.contains("TICER fmax"), "{log}");
    for text in [
        "warning:",
        "t_edge=2.000000e-12 s",
        "bandwidth 1.750000e11 Hz",
        "0.35 / t_edge",
        "TICER fmax=1.000000e9 Hz",
    ] {
        assert!(log.contains(text), "{log}");
    }
}

#[test]
fn mx_checks_falling_pwl_ramps_and_ignores_plateaus() {
    let log = simulate("V1 in 0 PWL(0 1 1p 1 11p 0)", &["--preset", "mx"]);
    assert!(
        log.contains("t_edge=1.000000e-11 s") && log.contains("TICER fmax=1.000000e10 Hz"),
        "{log}"
    );
    let quiet = simulate("V1 in 0 PWL(0 1 1p 1 51p 0)", &["--preset", "mx"]);
    assert!(!quiet.contains("TICER fmax"), "{quiet}");
}

#[test]
fn no_warning_without_ticer_or_when_band_covers_edges() {
    let source = "V1 in 0 pulse(0 1 0 10p 20p 1p 50p)";
    for args in [["--condense", "on"], ["--rc-fmax", "35G"]] {
        let log = simulate(source, &args);
        assert!(!log.contains("TICER fmax"), "{log}");
    }
}

#[test]
fn edges_starting_at_or_after_tstop_are_quiet() {
    for source in [
        "V1 in 0 pulse(0 1 1n 1p 1p 1n 5n)",
        "V1 in 0 pulse(0 1 0 40p 1p 20p 100p)",
        "V1 in 0 pwl(0 0 50p 0 51p 1)",
        "V1 in 0 pwl(0 0 1n 0 1001p 1)",
    ] {
        let log = simulate(source, &["--preset", "mx", "--verbose"]);
        assert!(log.contains("reduction_count=1"), "{source}\n{log}");
        assert!(!log.contains("TICER fmax"), "{source}\n{log}");
    }
}

#[test]
fn mx_without_eliminated_nodes_is_quiet() {
    let log = simulate_deck(
        "V1 in 0 pulse(0 1 0 1p 1p 1n 5n)\nR1 in out 1\nR2 out 0 10",
        &["--preset", "mx", "--verbose"],
    );
    assert!(log.contains("reduction_count=0"), "{log}");
    assert!(!log.contains("TICER fmax"), "{log}");
}

#[test]
fn zero_elimination_notice_does_not_suppress_a_later_bandwidth_warning() {
    let body = ".param cap=1n
.step param cap list 1n 1f
V1 in 0 pulse(0 1 0 40p 2p 1p 100p)
R1 in x 1
C1 x 0 {cap}
R2 x out 10
C2 out 0 1p";
    let log = simulate_deck(body, &["--rc-fmax", "10G", "--verbose"]);
    let (first, second) = log.split_once("sim tstop=").unwrap();
    assert!(first.contains("--rc-fmax eliminated 0 nodes"), "{log}");
    assert!(!first.contains("TICER fmax"), "{log}");
    assert!(second.contains("reduction_count=1"), "{log}");
    assert_eq!(second.matches("TICER fmax").count(), 1, "{log}");
}

#[test]
fn fast_fall_warns_before_transient_initialization_fails() {
    let body = format!("V1 in 0 pulse(0 1 0 40p 2p 1p 100p)\nV2 clash 0 1\nV3 clash 0 0\n{RC}");
    let run = run(&body, &["--preset", "mx"]);
    let log = String::from_utf8(run.stderr).unwrap();
    assert!(!run.status.success(), "{log}");
    let (before_error, _) = log.split_once("ideal constraint conflict").unwrap();
    assert!(before_error.contains("t_edge=2.000000e-12 s"), "{log}");
    assert_eq!(log.matches("TICER fmax").count(), 1, "{log}");
}
