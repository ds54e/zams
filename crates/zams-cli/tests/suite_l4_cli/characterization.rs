use super::{json, scratch};
use std::{fs, process::Command};

const SPEC: &str = include_str!("../../examples/macro/cell.toml");

fn characterize(spec: &str, threads: &str, audit: bool) -> (String, json::Json) {
    let dir = scratch("macro audit");
    fs::write(
        dir.join("inv.sp"),
        include_str!("../../examples/macro/inv.sp"),
    )
    .unwrap();
    fs::write(dir.join("macro.toml"), spec).unwrap();
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(&dir).args([
        "char",
        "--liberty",
        "macro.toml",
        "--out",
        "cell.lib",
        "--threads",
        threads,
        "--json",
    ]);
    if audit {
        cmd.arg("--audit");
    }
    let out = cmd.output().unwrap();
    assert!(out.status.success(), "{out:?}");
    let lib = fs::read_to_string(dir.join("cell.lib")).unwrap();
    fs::remove_dir_all(dir).unwrap();
    (lib, json::parse(std::str::from_utf8(&out.stdout).unwrap()))
}

fn check_charge(spec: &str, volts: f64, threads: &str) -> f64 {
    let (lib, report) = characterize(spec, threads, true);
    let cap_pf: f64 = lib
        .split_once("capacitance : ")
        .unwrap()
        .1
        .split_once(';')
        .unwrap()
        .0
        .parse()
        .unwrap();
    let charges = report["summary"]["pin_charges"].array();
    assert_eq!(charges.len(), 1);
    assert_eq!(charges[0]["cell"].string(), "Mac");
    assert_eq!(charges[0]["pin"].string(), "a");
    let q = charges[0]["charge"].number();
    assert!(q > 0. && (q - cap_pf * 1e-12 * volts).abs() < q * 1e-14);
    q
}

#[test]
fn macro_arc_charge_matches_liberty_across_threads() {
    assert_eq!(
        check_charge(SPEC, 1., "1").to_bits(),
        check_charge(SPEC, 1., "4").to_bits()
    );
}

#[test]
fn macro_without_arc_uses_input_rail_for_charge() {
    let spec = SPEC
        .split_once("arcs=")
        .unwrap()
        .0
        .replace("input:vdd", "input:aux");
    check_charge(&spec, 0.8, "1");
}

#[test]
fn macro_omitted_capacitance_has_no_charge() {
    let spec = SPEC.split_once("states=").unwrap().0.to_owned() + "states=[\"0\"]\n";
    let (lib, report) = characterize(&spec, "1", true);
    assert!(!lib.contains("capacitance : "));
    assert!(report["summary"]["pin_charges"].array().is_empty());
    assert!(!report["summary"]["warnings"].array().is_empty());
}

#[test]
fn macro_charge_requires_audit() {
    let (_, report) = characterize(SPEC, "1", false);
    assert!(report["summary"]["pin_charges"].array().is_empty());
}
