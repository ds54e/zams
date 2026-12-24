#[path = "../support/char28.rs"]
mod support;
use std::fs;
use support::Case;
const SPEC: &str = "netlist=\"rail.sp\"\n[macro]\nname=\"Rail\"\nsupplies=[\"vdd:1\"]";
#[test]
fn exit_priority_and_atomic_publication() {
    let dir = Case::new();
    let deck = dir.0.join("rail.sp");
    fs::write(&deck, "* rail\nr1 vdd 0 100k\n.end\n").unwrap();
    let (_, json) = dir.run(&format!("max_leakage_w=1.0001e-5\n{SPEC}"), &[]);
    assert!(json.contains("\"status\":\"PASS\""));
    let dest = dir.0.join("cell.lib");
    fs::write(&dest, "prior").unwrap();
    for (prefix, flags, code) in [
        (
            "max_leakage_w=9.999e-6\n",
            vec!["--strict-external-check"],
            1,
        ),
        ("", vec!["--invalid"], 2),
        ("unknown=1\n", vec![], 3),
        ("", vec!["--strict-external-check"], 5),
    ] {
        let o = dir
            .command(&format!("{prefix}{SPEC}"))
            .env("PATH", &dir.0)
            .args(flags)
            .output()
            .unwrap();
        assert_eq!(
            o.status.code(),
            Some(code),
            "{}",
            String::from_utf8_lossy(&o.stderr)
        );
        assert_eq!(fs::read_to_string(&dest).unwrap(), "prior");
    }
    fs::write(&deck, "* conflicting sources\nvbad vdd 0 2\n.end\n").unwrap();
    let o = dir.command(SPEC).output().unwrap();
    assert_eq!(o.status.code(), Some(4));
    assert_eq!(fs::read_to_string(&dest).unwrap(), "prior");
    fs::remove_file(dest).unwrap();
    fs::create_dir(dir.0.join("cell.lib")).unwrap();
    assert_eq!(dir.command(SPEC).output().unwrap().status.code(), Some(6));
}
#[test]
fn optional_missing_validator_is_explicit() {
    let dir = Case::new();
    fs::write(dir.0.join("rail.sp"), "* rail\nr1 vdd 0 100k\n.end\n").unwrap();
    let out = dir.command(SPEC).env("PATH", &dir.0).output().unwrap();
    assert!(out.status.success());
    assert!(String::from_utf8_lossy(&out.stdout).contains("NOT_CHECKED"));
}

#[test]
fn hidden_limit_and_slack_guards() {
    let dir = Case::new();
    let dest = dir.0.join("cell.lib");
    fs::write(&dest, "prior").unwrap();
    let spec = "cell=\"NAND2\"\nslews_ps=[20]\nloads_ff=[10]\nmax_hidden_j=0";
    assert_eq!(dir.command(spec).output().unwrap().status.code(), Some(1));
    fs::write(
        dir.0.join("inv.sp"),
        include_str!("../../examples/macro/inv.sp"),
    )
    .unwrap();
    let spec = include_str!("../../examples/macro/cell.toml");
    let has_sta = ["sta", "opensta"].iter().any(|name| {
        matches!(
            std::process::Command::new(name).arg("-version").output(),
            Ok(o) if o.status.success()
        )
    });
    if has_sta {
        let point = dir.0.join("point.json");
        fs::write(
            point,
            "{\"slew_ps\":30,\"load_ff\":15,\"arrival_ps\":10,\"required_ps\":15}",
        )
        .unwrap();
        let out = dir
            .command(&format!("min_slack_ps=0\n{spec}"))
            .args(["--sta-context", "point.json"])
            .output()
            .unwrap();
        assert_eq!(
            out.status.code(),
            Some(1),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
    } else {
        assert_ne!(
            std::env::var("ZAMS_REQUIRE_OPENSTA").as_deref(),
            Ok("1"),
            "ZAMS_REQUIRE_OPENSTA=1 but sta/opensta not found"
        );
    }
    let undeclared = spec.replace("input:vdd", "input:unknown");
    assert_eq!(
        dir.command(&undeclared).output().unwrap().status.code(),
        Some(3)
    );
    assert_eq!(fs::read_to_string(dest).unwrap(), "prior");
}

#[test]
fn interval_straddling_leakage_limit_preserves_prior_library() {
    let dir = Case::new();
    fs::write(
        dir.0.join("rail.sp"),
        "* bias plus reverse diode\nr1 vdd 0 1g\n.model d0 d(is=1e-25)\nd1 0 vdd d0\n.end\n",
    )
    .unwrap();
    let path = dir.0.join("cell.lib");
    fs::write(&path, "prior").unwrap();
    let o = dir
        .command(&format!("max_leakage_w=1.0005e-9\n{SPEC}"))
        .output()
        .unwrap();
    assert_eq!(
        o.status.code(),
        Some(5),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(String::from_utf8_lossy(&o.stdout).contains("INCONCLUSIVE"));
    assert_eq!(fs::read_to_string(path).unwrap(), "prior");
}
