//! Exercise the installed-user workflow with no inherited Zams settings.
#![forbid(unsafe_code)]
#[path = "../support/cold_cli.rs"]
mod cold_cli;
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

use cold_cli::Bench;
use std::{fs, path::Path, process::Command};

const DIVIDER: &str = "V1 in 0 2 AC 1\nR1 in out 1k\nR2 out 0 1k";

#[test]
fn install_doctor_op_and_repair_without_overrides() {
    let b = Bench::new();
    let src = Path::new(env!("CARGO_MANIFEST_DIR"));
    let stage = b.0.join("stage");
    fs::create_dir(&stage).unwrap();
    for (name, descriptor) in [
        ("bsim4_ecl", "bsim4_ecl"),
        ("psp103", "PSP103VA"),
        ("bsim3v3", "bsim3v3"),
    ] {
        let file = format!("{name}.osdi");
        let engine = native::build_dir().join(&file);
        native::compile(
            &src.join("tests/pdk/router_model.c"),
            &engine,
            &["-DMOCK_BATCH", &format!(r#"-DMODEL_NAME="{descriptor}""#)],
        );
        fs::copy(engine, stage.join(file)).unwrap();
    }
    for name in ["LICENSE", "NOTICE"] {
        fs::write(stage.join(name), "Local test fixture").unwrap();
    }
    let target = format!("{}-{}", std::env::consts::OS, std::env::consts::ARCH);
    let package = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .current_dir(&b.0)
        .arg(src.join("../../scripts/build_osdi_archive.py"))
        .args(["--input-dir", "stage", "--target", &target])
        .output()
        .unwrap();
    assert!(package.status.success(), "{package:?}");
    let receipt = String::from_utf8(package.stdout).unwrap();
    let (digest, file) = receipt.trim().split_once("  ").unwrap();
    let archive = format!("dist/{file}");
    let install = [
        "pdk",
        "install",
        "--from-archive",
        &archive,
        "--sha256",
        digest,
    ];
    b.deck(".model foo nmos level=54\nVd d 0 1\nR1 d out 1\nM1 out 0 0 0 foo\n.save v(out)\n.op");
    let op = ["op", "case.sp"];
    let pointer = b.0.join("data/zams/osdi/current");
    for round in 0..2 {
        if round == 1 {
            fs::write(&pointer, []).unwrap();
            let err = b.error(&op);
            assert!(err.contains("64 hexadecimal SHA-256 digits"), "{err}");
        }
        b.ok(&install);
        assert_eq!(fs::read_to_string(&pointer).unwrap().trim(), digest);
        let report = b.ok(&["pdk", "doctor", "--format", "json"]);
        // Doctor reports the BSIM4 and PSP103 kits. BSIM3 has no kit entry.
        assert!(
            report.contains(r#""bsim4-ecl":{"descriptor":"bsim4_ecl","installed":true"#),
            "{report}"
        );
        for name in ["bsim4_ecl", "psp103"] {
            assert!(report.contains(&format!("{name}.osdi")), "{report}");
        }
        assert!(report.contains(digest), "{report}");
        let result = b.ok(&op);
        // router_model.c stamps 20 S for this NMOS. With a 1 ohm
        // pull-up the installed engine must produce 1 / (1 + 20) volts.
        let mut lines = result.lines();
        assert_eq!(lines.next(), Some("v(out)"), "{result}");
        let voltage: f64 = lines.next().unwrap().parse().unwrap();
        assert!((voltage - 1. / 21.).abs() < 1e-14, "{result}");
    }
}

#[test]
fn relative_cache_falls_back_but_relative_engine_root_is_invalid() {
    let b = Bench::new();
    b.deck(&format!("{DIVIDER}\n.op"));
    let doctor = ["pdk", "doctor"];
    let out = b
        .command(&doctor)
        .env("XDG_CACHE_HOME", "rel")
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    let report = String::from_utf8(out.stdout).unwrap();
    let fallback =
        b.0.join("home")
            .join(".cache")
            .join("zams/osdi")
            .join("pdk");
    assert!(
        report.contains(&format!("PDK cache {}", fallback.display())),
        "{report}"
    );
    for args in [doctor, ["op", "case.sp"], ["-b", "case.sp"]] {
        let out = b
            .command(&args)
            .env("ZAMS_OSDI_DIR", "rel")
            .output()
            .unwrap();
        assert!(!out.status.success(), "{args:?} {out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("ZAMS_OSDI_DIR must be an absolute path"),
            "{out:?}"
        );
    }
    assert!(!b.0.join("rel").exists());
}

#[test]
fn save_all_keeps_node_voltages_and_adds_branch_currents() {
    let b = Bench::new();
    b.deck(&format!(
        "{DIVIDER}\n.option savecurrents\n.save all\n.tran 1n 2n"
    ));
    b.ok(&["-b", "case.sp", "--raw-ascii"]);
    let raw = b.text("case.raw");
    for label in ["v(in)", "v(out)", "i(v1)"] {
        assert_eq!(raw.matches(label).count(), 1, "{raw}");
    }
}

#[test]
fn unresolved_measurement_leaves_raw_and_json_results() {
    let b = Bench::new();
    b.deck(&format!(
        "{DIVIDER}\n.tran 1n 2n\n.meas tran peak max v(out)\n.meas tran missed find v(out) at=1"
    ));
    let out = b.run(&["-b", "case.sp", "--raw-ascii", "--json"], false);
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("missed"),
        "{out:?}"
    );
    let json = String::from_utf8(out.stdout).unwrap();
    assert!(
        json.contains(r#""missed":null"#) && json.contains(r#""peak":1"#),
        "{json}"
    );
    let raw = b.text("case.raw");
    assert!(raw.contains("v(out)") && raw.contains("Values:"), "{raw}");
    let file = b.run(&["-b", "case.sp", "-o", "results.json", "--json"], false);
    assert_eq!(
        b.text("results.json"),
        String::from_utf8(file.stdout).unwrap()
    );
    assert!(b.text("results.json").contains(r#""missed":null"#));
}

#[test]
fn mixed_analyses_publish_one_plot_each_in_deck_order() {
    let b = Bench::new();
    b.deck("V1 in 0 SIN(0 1 1k)\nR1 in out 1k\nR2 out 0 3k\n.op\n.tf v(out) V1\n.sens v(out)\n.tran 10u 2m\n.four 1k v(out)");
    let json = b.ok(&["-b", "case.sp", "--json", "--raw-ascii"]);
    let analyses: Vec<_> = json
        .split(r#""analysis":""#)
        .skip(1)
        .map(|s| s.split('"').next().unwrap())
        .collect();
    assert_eq!(analyses, ["op", "tf", "sens", "tran", "four"], "{json}");
    assert!(
        json.contains(r#""gain":0.75"#) && json.contains("thd_percent"),
        "{json}"
    );
    assert_eq!(b.text("case.raw").matches("Plotname:").count(), 5);
}

#[test]
fn ac_to_vcd_fails_before_opening_models() {
    let b = Bench::new();
    b.deck(&format!("pre_osdi missing.osdi\n{DIVIDER}\n.ac lin 2 1 2"));
    let err = b.error(&["-b", "case.sp", "-o", "out.vcd"]);
    assert!(
        err.contains("out.vcd") && err.contains(".tran") && !err.contains("missing.osdi"),
        "{err}"
    );
    assert!(!b.0.join("out.vcd").exists());
}

#[cfg(unix)]
#[test]
fn icarus_display_bytes_and_executable_recording_replacement() {
    use std::os::unix::fs::PermissionsExt;
    if let Err(error) = Command::new("iverilog").arg("-V").output() {
        assert_eq!(error.kind(), std::io::ErrorKind::NotFound);
        eprintln!("Skipping missing iverilog");
        return;
    }
    let b = Bench::new();
    b.deck("Vdd vdd 0 1\nVclk clk 0 0\nRload pad 0 1k\n.tran 1p 3p");
    fs::write(
        b.0.join("map.json"),
        r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"a2d":[{"port":"clk","node":"clk"}],"d2a":[{"port":"q","node":"pad"}]}}}"#,
    )
    .unwrap();
    let wave = b.0.join("cosim.xwf2");
    let simulate = |value| {
        fs::write(
            b.0.join("top.sv"),
            format!(
                r#"module Top(input logic clk, output logic q);
            always_ff @(negedge clk) q <= 1'b{value};
            initial $display("%c", 8'hB0);
        endmodule"#
            ),
        )
        .unwrap();
        let out = b.run(
            &[
                "cosim",
                "case.sp",
                "--top",
                "Top",
                "--connect",
                "map.json",
                "--mode",
                "sampled",
                "--digital-backend",
                "icarus",
                "--sv",
                "top.sv",
                "--sync",
                "sv",
            ],
            true,
        );
        assert!(
            out.stdout.split(|c| *c == b'\n').any(|line| line == [0xb0]),
            "{out:?}"
        );
        fs::read(&wave).unwrap()
    };
    let before = simulate(1);
    fs::set_permissions(&wave, fs::Permissions::from_mode(0o755)).unwrap();
    assert_ne!(before, simulate(0));
}
