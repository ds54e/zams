//! Run each family independently so a regression in one cannot hide the others.
#[path = "../../../zams-solve/tests/support/libm.rs"]
mod libm;
use std::process::Command;

fn check(family: &str) {
    let output = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/schema_v1"))
        .args([
            "-I",
            "-B",
            "contract.py",
            env!("CARGO_BIN_EXE_zams"),
            family,
        ])
        .args(
            (cfg!(all(
                target_os = "linux",
                target_env = "gnu",
                target_arch = "x86_64"
            )) && libm::legacy_hypot())
            .then_some("glibc234"),
        )
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn dc() {
    check("dc");
}

#[test]
fn ac() {
    check("ac");
}

#[test]
fn tran() {
    check("tran");
}

#[test]
fn hb() {
    check("hb");
}

#[test]
fn pnoise() {
    check("pnoise");
}

#[test]
fn cosim() {
    check("cosim");
}

#[test]
fn mismatch() {
    check("mismatch");
}

#[test]
fn cli_errors_leave_stdout_empty() {
    check("errors");
}

#[test]
fn pz() {
    check("pz");
}

#[test]
fn flicker() {
    check("flicker");
}

#[test]
fn linear() {
    check("linear");
}

#[test]
fn spectrum() {
    check("spectrum");
}

#[test]
fn periodic() {
    check("periodic");
}

#[test]
fn rf() {
    check("rf");
}

#[test]
fn soa() {
    check("soa");
}
