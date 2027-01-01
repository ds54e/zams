use super::{boundary::scalar, success, xezim, Bench};
use std::process::Output;

fn fixture(dut: &str, bindings: &str) -> Bench {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "HDL inputs\nVdd vdd 0 1\nVa a 0 0\nRq q 0 1k\n.tran 1p 5p\n.end\n",
    );
    b.put("dut.sv", dut);
    b.put("map.json", &format!(r#"{{"schema_version":3,"structure":{{"bindings":{bindings},"ports":{{"a2d":[{{"port":"a","node":"a"}}],"d2a":[{{"port":"q","node":"q"}}]}}}}}}"#));
    b
}

fn reject(out: Output, diagnostic: &str) {
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(3), "{stderr}");
    assert!(stderr.contains(diagnostic), "{diagnostic}: {stderr}");
}

#[test]
fn rejects_unbound_ansi_and_non_ansi_inputs_and_bad_bulk_rules() {
    for dut in [
        "module sar(input a, scan, output q); assign q=a; endmodule",
        "module sar(a, .scan(internal), q); input a,internal; output q; assign q=a; endmodule",
    ] {
        for (policy, diagnostic) in [
            ("{}", "COSIM-INPUT-UNBOUND"),
            (r#"{"open":["test_*"]}"#, "COSIM-INPUT-NO-MATCH"),
            (r#"{"open":["scan","s*"]}"#, "COSIM-INPUT-DUPLICATE"),
            (r#"{"tie":{"a":1}}"#, "COSIM-INPUT-DUPLICATE"),
        ] {
            let b = fixture(dut, policy);
            reject(
                b.cosim("dut.sp", &["--digital-backend", "icarus"]),
                diagnostic,
            );
            assert!(!b.0.join("cosim.zwf").exists());
        }
    }
    let dut = "module sar(input a, input logic scan=1'b1, output q); assign q=scan; endmodule";
    for policy in [r#"{"unmapped":"open"}"#, r#"{"open":["sc*"]}"#] {
        let b = fixture(dut, policy);
        reject(
            b.cosim("dut.sp", &["--digital-backend", "icarus"]),
            "COSIM-INPUT-UNBOUND",
        );
    }
    let b = fixture(dut, r#"{"open":["scan"]}"#);
    reject(
        b.cosim("dut.sp", &["--digital-backend", "icarus"]),
        "COSIM-INPUT-OPEN",
    );
}

#[test]
fn resolved_associations_drive_the_dut_and_report_the_expanded_table() {
    let dut = "module sar(input a,scan_en,scan_i,en, input logic rst=1'b1, output q); assign q = ~a && en && rst && (scan_en === 1'bz) && (scan_i === 1'bz); endmodule";
    for policy in [
        r#"{"use_default":["rst"],"open":["scan_*"],"tie":{"en":"1'b1"}}"#,
        r#"{"unmapped":"open","use_default":["rst"],"tie":{"en":"1'b1"}}"#,
    ] {
        let b = fixture(dut, policy);
        let args = [
            "--digital-backend",
            "icarus",
            "--no-wave",
            "--probe",
            "d(q)",
        ];
        let text = success(b.cosim("dut.sp", &args));
        assert_eq!(scalar(&text, "d(q)"), 1.);
        let json = success(b.cosim("dut.sp", &[&args[..], &["--json"]].concat()));
        assert!(json.contains(r#""input_bindings":[{"port":"a","kind":"connect"},{"port":"en","kind":"tie","value":"1'b1"},{"port":"rst","kind":"use_default"},{"port":"scan_en","kind":"open"},{"port":"scan_i","kind":"open"}]"#), "{json}");
    }
}

#[test]
fn xezim_distinguishes_explicit_open_from_omission() {
    let Some(exe) = xezim::binary() else { return };
    let b = fixture("module sar(input a, input logic p=1'b1, r=1'b1, output q); assign q = ~a && (p === 1'bz) && r; endmodule", r#"{"open":["p"],"use_default":["r"]}"#);
    let text = success(b.cosim(
        "dut.sp",
        &[
            "--digital-backend",
            "xezim",
            "--digital-bin",
            exe.to_str().unwrap(),
            "--probe",
            "d(q)",
            "--no-wave",
        ],
    ));
    assert_eq!(scalar(&text, "d(q)"), 1.);
}

const INV: &str = "library ieee;
use ieee.std_logic_1164.all;
entity inv is port(a : in std_logic; q : out std_logic); end entity;
architecture rtl of inv is begin q <= not a; end architecture;";
const TOP: &str = "module sar(input a,output q); inv u(.a(a),.q(q)); endmodule";

#[test]
fn vhdl_dependencies_require_a_capable_backend_before_compilation() {
    let b = fixture(TOP, "{}");
    b.put("inv.vhdl", INV);
    b.put("project.f", "inv.vhdl");
    for backend in ["icarus", "celox", "verilator"] {
        reject(
            b.cosim(
                "dut.sp",
                &[
                    "-f",
                    "project.f",
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    "missing",
                ],
            ),
            "COSIM-HDL-UNSUPPORTED",
        );
    }
}

#[test]
fn vhdl_entity_requires_a_default_for_open_inputs() {
    let b = fixture(TOP, r#"{"open":["scan"]}"#);
    b.put(
        "peer.vhd",
        "entity sar is port (a, scan : in bit; q : out bit); end entity;",
    );
    reject(
        b.command(&[
            "cosim",
            "dut.sp",
            "peer.vhd",
            "--top",
            "sar",
            "--connect",
            "map.json",
            "--digital-backend",
            "cmd",
            "--digital-bin",
            "missing",
        ])
        .output()
        .unwrap(),
        "COSIM-INPUT-OPEN",
    );
}

#[cfg(unix)]
#[test]
fn xezim_sv_top_enables_vhdl_for_compile_and_run() {
    let Some(exe) = xezim::binary() else { return };
    for (file, backend, args) in [
        ("inv.vhd", "auto", &["inv.vhd"][..]),
        ("inv.vhdl", "xezim", &["-f", "project.f"][..]),
    ] {
        let b = fixture(TOP, "{}");
        b.put(file, INV);
        b.put("project.f", file);
        super::executable::write(
            &b.0.join("xe"),
            r#"#!/bin/sh
printf '%s\n' "$*" >> "$ARGS_LOG"
exec "$REAL_XEZIM" "$@"
"#,
        )
        .unwrap();
        let out = b
            .command(
                &[
                    &[
                        "cosim",
                        "dut.sp",
                        "dut.sv",
                        "--top",
                        "sar",
                        "--connect",
                        "map.json",
                        "--digital-backend",
                        backend,
                        "--digital-bin",
                        "./xe",
                        "--probe",
                        "d(q)",
                        "--no-wave",
                    ][..],
                    args,
                ]
                .concat(),
            )
            .env("ARGS_LOG", b.0.join("argv"))
            .env("REAL_XEZIM", &exe)
            .output()
            .unwrap();
        let text = success(out);
        assert_eq!(scalar(&text, "d(q)"), 1.);
        let log = String::from_utf8(b.bytes("argv")).unwrap();
        let calls: Vec<_> = log.lines().filter(|s| s.contains("cosim.xezbc")).collect();
        assert_eq!(calls.len(), 2, "{log}");
        assert!(
            calls[0].contains("--compile") && calls[0].contains(file),
            "{log}"
        );
        for call in calls {
            assert_eq!(
                call.split_whitespace()
                    .filter(|arg| *arg == "--ena-vhd")
                    .count(),
                1,
                "{log}"
            );
        }
    }
}

#[test]
fn ckp5_binds_the_project_and_rejects_ckp4_without_migration() {
    let b = fixture("`include \"logic.svh\"\n", r#"{"tie":{"en":1}}"#);
    let source = "module sar(input a,en,output q); assign q=a & en; endmodule";
    b.put("logic.svh", source);
    let args = ["--digital-backend", "icarus"];
    let run = |opts: &[&str]| b.cosim("dut.sp", &[&args[..], opts].concat());
    success(run(&["--save-state", "cut", "--save-at", "2ps"]));
    let bytes = b.bytes("cut");
    assert!(bytes.starts_with(b"ZAMSCOSIMCKP5"));
    let text = String::from_utf8_lossy(&bytes);
    for marker in [
        "backend=icarus\n",
        "project_sha256=",
        "input_bindings=[",
        r#""kind":"tie","value":"1""#,
        "sample_region=settled\n",
    ] {
        assert!(text.contains(marker), "{marker}");
    }
    assert!(!text.contains("sync="));
    // Recompute the file checksum so these exercise the semantic checks.
    for (field, changed, reason) in [
        (r#""value":"1""#, r#""value":"0""#, "input_bindings"),
        (
            "sample_region=settled",
            "sample_region=invalid",
            "sample_region",
        ),
    ] {
        use zams_cli::pdk_install::{hex, sha256_bytes};
        let mut body = bytes[..bytes.len() - 64].to_vec();
        let start = body
            .windows(field.len())
            .position(|w| w == field.as_bytes())
            .unwrap();
        body[start..start + field.len()].copy_from_slice(changed.as_bytes());
        body.extend(hex(&sha256_bytes(&body)).as_bytes());
        std::fs::write(b.0.join("changed"), body).unwrap();
        reject(run(&["--restart", "changed", "--no-wave"]), reason);
    }
    success(run(&[
        "--restart",
        "cut",
        "--wave-out",
        "warm.zwf",
        "--event-log",
        "warm.events",
    ]));
    for ext in ["events", "zwf"] {
        assert_eq!(
            b.bytes(&format!("cosim.{ext}")),
            b.bytes(&format!("warm.{ext}"))
        );
    }
    b.put("old", "ZAMSCOSIMCKP4");
    reject(
        run(&["--restart", "old", "--no-wave"]),
        "CKP4 is unsupported",
    );
    b.put("logic.svh", &format!("{source}\n// suffix-only edit"));
    reject(run(&["--restart", "cut", "--no-wave"]), "project_sha256");
    reject(
        b.cosim(
            "dut.sp",
            &[
                "--restart",
                "cut",
                "--no-wave",
                "--digital-backend",
                "sv-cmd",
                "--digital-bin",
                "missing",
            ],
        ),
        "backend",
    );
}
