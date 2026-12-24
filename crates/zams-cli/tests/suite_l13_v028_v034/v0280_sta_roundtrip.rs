#[path = "../support/char28.rs"]
mod support;
use std::{fs, process::Command};
use support::Case;
const SPEC: &str = include_str!("../../examples/macro/cell.toml");
fn opensta_available() -> bool {
    for name in ["sta", "opensta"] {
        match Command::new(name).arg("-version").output() {
            Ok(o) if o.status.success() => return true,
            Ok(_) => {}
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => panic!("cannot probe {name}: {e}"),
        }
    }
    assert_ne!(
        std::env::var("ZAMS_REQUIRE_OPENSTA").as_deref(),
        Ok("1"),
        "ZAMS_REQUIRE_OPENSTA=1 but sta/opensta not found"
    );
    false
}
fn fixture() -> Case {
    let dir = Case::new();
    fs::write(
        dir.0.join("inv.sp"),
        include_str!("../../examples/macro/inv.sp"),
    )
    .unwrap();
    dir
}
#[test]
fn opensta_design_feedback_and_determinism() {
    if !opensta_available() {
        return;
    }
    let dir = fixture();
    let (lib, _) = dir.run(SPEC, &["--strict-external-check"]);
    fs::write(
        dir.0.join("top.v"),
        "module top(input a,output y); Mac u(.a(a),.y(y)); endmodule\n",
    )
    .unwrap();
    fs::write(
        dir.0.join("top.sdc"),
        "set_input_transition 0.03 a\nset_load 0.015 y\n",
    )
    .unwrap();
    let output = Command::new(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../scripts/sta_macro.sh"
    ))
    .current_dir(&dir.0)
    .args(["cell.lib", "top.v", "top.sdc", "top", "u/a", "u/y"])
    .output()
    .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    fs::write(dir.0.join("point.json"), output.stdout).unwrap();
    let mut reference = None;
    for n in ["1", "4", "12", "20"] {
        for cold in [true, false] {
            let mut flags = vec!["--sta-context", "point.json", "--threads", n];
            if cold {
                flags.push("--cold");
            }
            let reverse = SPEC.replace("20,40", "40,20").replace("10,20", "20,10");
            let (model, json) = dir.run(if cold { &reverse } else { SPEC }, &flags);
            assert_eq!(model, lib);
            assert!(json.contains("\"internal_w\":") && json.contains("\"arrival_ps\":[30."));
            let raw = json
                .split_once("\"sta\":[")
                .unwrap()
                .1
                .split([':', ',', '[', ']', '}'])
                .filter_map(|s| s.trim().parse::<f64>().ok())
                .map(f64::to_bits)
                .collect::<Vec<_>>();
            assert!(raw.len() > 20);
            assert_eq!(&raw, reference.get_or_insert(raw.clone()));
        }
    }
}
#[test]
fn rejects_extrapolation_and_malformed_context() {
    let dir = fixture();
    for point in [
        "{\"slew_ps\":41,\"load_ff\":12,\"arrival_ps\":0}",
        "{\"slew_ps\":30,\"load_ff\":5,\"arrival_ps\":0}",
        "{",
        "{}",
    ] {
        fs::write(dir.0.join("point.json"), point).unwrap();
        let out = dir
            .command(SPEC)
            .args(["--sta-context", "point.json"])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(3));
        assert!(!dir.0.join("cell.lib").exists());
    }
}
#[cfg(unix)]
#[test]
fn validator_requires_version_clean_log_and_real_measurements() {
    use std::os::unix::fs::PermissionsExt;
    let dir = fixture();
    let tool = dir.0.join("sta");
    for (version, extra, code) in [
        ("3.0.0", "", 5),
        ("3.1.0", "echo Warning", 4),
        ("3.1.0", "", 4),
    ] {
        fs::write(&tool,format!("#!/bin/sh\nif [ \"$1\" = -version ]; then echo {version}; exit; fi\necho ZAMSCHAR_LOADED zams 1\n{extra}\n")).unwrap();
        fs::set_permissions(&tool, fs::Permissions::from_mode(0o755)).unwrap();
        let out = dir
            .command(SPEC)
            .env("PATH", &dir.0)
            .arg("--strict-external-check")
            .output()
            .unwrap();
        assert_eq!(
            out.status.code(),
            Some(code),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(!dir.0.join("cell.lib").exists());
    }
}

#[test]
fn opensta_input_energy_uses_iq_duty_and_extrapolates() {
    if !opensta_available() {
        return;
    }
    let dir = Case::new();
    fs::write(
        dir.0.join("iq.lib"),
        include_str!("../support/char28/iq.lib"),
    )
    .unwrap();
    fs::write(
        dir.0.join("top.v"),
        "module top(input d, input clk, output q); DF u (.d(d),.clk(clk),.q(q)); endmodule\n",
    )
    .unwrap();
    let version = Command::new("sta").arg("-version").output().unwrap();
    assert_eq!(String::from_utf8(version.stdout).unwrap().trim(), "3.1.0");
    // Start a fresh timing graph for each slew. Changing transition alone
    // does not invalidate a previously computed power report on 3.1.0.
    for slew in [0.1, 0.3] {
        let tcl = format!(
            "read_liberty iq.lib
read_verilog top.v
link_design top
create_clock -period 1 clk
set_input_transition {slew} d
foreach duty {{0.2 0.8}} {{
set_power_activity -input_ports [get_ports d] -density 0.1 -duty $duty
report_power -instances u -digits 12
}}\n"
        );
        fs::write(dir.0.join("iq.tcl"), tcl).unwrap();
        let answer = Command::new("sta")
            .current_dir(&dir.0)
            .env("HOME", &dir.0)
            .args(["-exit", "iq.tcl"])
            .output()
            .unwrap();
        assert!(answer.status.success());
        let log = String::from_utf8(answer.stdout).unwrap();
        let watts = log
            .lines()
            .filter(|l| l.ends_with(" u"))
            .map(|l| l.split_whitespace().next().unwrap().parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(watts.len(), 2);
        for (actual, duty) in watts.iter().zip([0.2, 0.8]) {
            let expected = 0.5 * (1. + 3.) * 1e-12 * (slew / 0.1) * 1e8 * duty;
            assert!((actual - expected).abs() < expected * 1e-5);
        }
    }
}
