//! Keep the release tests at crate scope. The allocator test re-executes
//! this binary with its exact module path under an address-space limit.
include!("v025_contract_and_robustness.rs");

#[cfg(unix)]
#[path = "../support/executable.rs"]
mod executable;

#[test]
fn rejects_unknown_malformed_and_duplicate_input_versions() {
    let scratch = Scratch::new();
    let dir = &scratch.0;
    for version in [
        "99",
        "1.00000000000000001",
        r#""2""#,
        "null",
        r#"2,"schema_version":1"#,
    ] {
        for (args, fields) in [
            (
                &["check", "--manifest", "input.json", "--json"][..],
                r#""cases":[{"name":"a","netlist":"a.sp"}]"#,
            ),
            (
                &["cosim", "--ie-report", "--connect", "input.json"],
                r#""auto_connect":false,"d2a":[{"port":"p","node":"p"}]"#,
            ),
        ] {
            fs::write(
                dir.join("input.json"),
                format!(r#"{{"schema_version":{version},{fields}}}"#),
            )
            .unwrap();
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(dir)
                .args(args)
                .output()
                .unwrap();
            assert_eq!(out.status.code(), Some(3), "{out:?}");
            assert!(
                String::from_utf8_lossy(&out.stderr).contains("schema_version"),
                "{out:?}"
            );
        }
    }
}

#[cfg(unix)]
#[test]
fn failed_probes_and_unknown_port_banners_cannot_downgrade_to_v1() {
    let scratch = Scratch::new();
    let dir = &scratch.0;
    fs::write(
        dir.join("deck.sp"),
        "boundary\nVdd vdd 0 1\nR1 pad 0 1k\n.tran 1p 3p\n.end\n",
    )
    .unwrap();
    fs::write(
        dir.join("map.json"),
        r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"d2a":[{"port":"y","node":"pad"}]}}}"#,
    )
    .unwrap();
    for (probe, version, status, extra) in [
        ("--protocol", 99, 1, &[] as &[&str]),
        ("--protocol", 3, 1, &[]),
        ("--protocol", 2, 0, &[]),
        ("--emit-ports", 99, 0, &[]),
    ] {
        let ports = probe == "--emit-ports";
        let edges = if ports { "// posedge negedge" } else { "" };
        fs::write(
            dir.join("dut.sv"),
            format!("module Top; endmodule {edges}\n"),
        )
        .unwrap();
        let banner = if ports { "// " } else { "" };
        executable::write(
            &dir.join("peer"),
            &format!(
                r#"#!/bin/sh
if [ "$1" = "{probe}" ]; then
    echo "{banner}ZAMS_COSIM_RUNNER_V{version}"
    exit {status}
fi
touch unexpected
exit 1
"#
            ),
        )
        .unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(dir)
            .args([
                "cosim",
                "--netlist",
                "deck.sp",
                "--connect",
                "map.json",
                "--sv",
                "dut.sv",
                "--top",
                "Top",
                "--digital-backend",
                "celox",
                "--digital-bin",
                "./peer",
            ])
            .args(extra)
            .output()
            .unwrap();
        let diagnostic = if version == 3 {
            "COSIM-RUNNER-UPGRADE"
        } else {
            "protocol mismatch"
        };
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(diagnostic),
            "{probe}: {out:?}"
        );
        assert!(!dir.join("unexpected").exists());
    }
}
