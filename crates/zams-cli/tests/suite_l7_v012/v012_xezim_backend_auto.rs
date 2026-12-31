//! Run an isolated CLI with only the simulators installed by each test.
#![cfg(unix)]

use std::{fs, path::PathBuf, process::Command};

#[path = "../support/executable.rs"]
mod executable;
#[path = "../support/test_dir.rs"]
mod test_dir;

struct Install(PathBuf);

impl Drop for Install {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Install {
    fn new() -> Self {
        let dir = test_dir::create("zams auto");
        fs::create_dir(dir.join("bin")).unwrap();
        // Only the copy process opens the executable for writing. Otherwise
        // a concurrent test can inherit that descriptor and cause ETXTBSY.
        assert!(Command::new("cp")
            .arg(env!("CARGO_BIN_EXE_zams"))
            .arg(dir.join("zams"))
            .status()
            .unwrap()
            .success());
        fs::write(dir.join("sar.sv"), include_str!("../cosim/sar.sv")).unwrap();
        fs::write(dir.join("sar.cir"), include_str!("../cosim/sar.cir")).unwrap();
        fs::write(dir.join("map.json"), include_str!("../cosim/map.json")).unwrap();
        fs::write(dir.join("rtl.f"), "sar.sv").unwrap();
        fs::write(dir.join("core.veryl"), "module sar {}").unwrap();
        Self(dir)
    }

    fn tool(&self, name: &str, body: &str) {
        let script = format!("#!/bin/sh\necho {name} \"$1\" >> calls\n{body}\nexit 42\n");
        executable::write(&self.0.join(name), &script).unwrap();
    }

    fn xezim(&self, name: &str, version: &str) {
        self.tool(
            name,
            &format!(
                r#"
if [ "$1" = -V ]; then echo 'xezim version {version}'; exit 0; fi
echo 'compile sentinel' >&2"#
            ),
        );
    }

    fn icarus(&self) {
        self.tool(
            "bin/iverilog",
            r#"
if [ "$1" = -V ]; then echo 'Icarus Verilog version 12.0 (stable)'; exit 0; fi"#,
        );
        self.tool("bin/vvp", "");
    }

    fn output(&self, args: &[&str]) -> std::process::Output {
        fs::write(self.0.join("calls"), "").unwrap();
        let out = Command::new(self.0.join("zams"))
            .current_dir(&self.0)
            .env_clear()
            .env("PATH", self.0.join("bin"))
            .args([
                "cosim",
                "--netlist",
                "sar.cir",
                "--connect",
                "map.json",
                "--top",
                "sar",
                "--wave-out",
                "run.zwf",
                "--event-log",
                "run.events",
            ])
            .args(args)
            .output()
            .unwrap();
        // Each stub fails at the selected compiler or runtime.
        assert!(!out.status.success(), "{out:?}");
        out
    }

    fn run(&self, args: &[&str]) -> String {
        String::from_utf8(self.output(args).stderr).unwrap()
    }

    fn calls(&self) -> String {
        fs::read_to_string(self.0.join("calls")).unwrap()
    }
}

#[test]
fn profile_reports_the_selected_backend_once_and_keeps_stderr_for_diagnostics() {
    let i = Install::new();
    let check = |expected: &str| {
        let out = i.output(&["--sv", "sar.sv", "--profile"]);
        assert_eq!(
            String::from_utf8(out.stdout).unwrap(),
            format!("auto_backend={expected}\n")
        );
        let error = String::from_utf8(out.stderr).unwrap();
        assert!(!error.contains("auto-selected"), "{error}");
        assert!(error.contains("compilation failed"), "{error}");
    };
    i.icarus();
    check("icarus 12.0");
    i.xezim("zams-xezim", "0.11.8");
    check("xezim 0.11.8");
}

#[test]
fn companion_beats_path_and_icarus_and_compile_failure_is_final() {
    let i = Install::new();
    i.xezim("zams-xezim", "0.11.8");
    i.xezim("bin/xezim", "0.12.0");
    i.icarus();
    fs::copy(i.0.join("sar.sv"), i.0.join("sar.v")).unwrap();
    for args in [
        &["--sv", "sar.sv"][..],
        &["--sv", "sar.v", "--digital-backend", "auto"],
        &["-f", "rtl.f", "--digital-backend", "auto"],
    ] {
        let error = i.run(args);
        assert!(error.contains("compile sentinel"), "{error}");
        assert_eq!(
            error.matches("auto-selected xezim 0.11.8").count(),
            1,
            "{error}"
        );
        assert_eq!(i.calls(), "zams-xezim -V\nzams-xezim --compile\n");
    }
}

#[test]
fn verified_path_version_and_runtime_failure_do_not_trigger_retry() {
    let i = Install::new();
    i.xezim("zams-xezim", "0.11.7");
    i.tool(
        "bin/xezim",
        r#"
case "$1" in
  -V) echo 'xezim version 0.11.10'; exit 0 ;;
  --compile) exit 0 ;;
esac
echo 'runtime sentinel' >&2"#,
    );
    i.icarus();
    let error = i.run(&["--sv", "sar.sv"]);
    assert!(error.contains("auto-selected xezim 0.11.10"), "{error}");
    for detail in ["runtime sentinel", "unexpected EOF", "exited with", "42"] {
        assert!(error.contains(detail), "{error}");
    }
    assert_eq!(
        i.calls(),
        "zams-xezim -V\nbin/xezim -V\nbin/xezim --compile\nbin/xezim --error-exit\n"
    );
}

#[test]
fn absent_old_and_unparseable_xezim_fall_back_to_icarus() {
    let i = Install::new();
    i.icarus();
    for version in [None, Some("0.11.7"), Some("0.11.8-rc1"), Some("unknown")] {
        if let Some(v) = version {
            i.xezim("bin/xezim", v);
        }
        let error = i.run(&["--sv", "sar.sv"]);
        assert!(error.contains("auto-selected icarus 12.0"), "{error}");
        assert!(i
            .calls()
            .ends_with("bin/iverilog -V\nbin/iverilog -g2012\n"));
    }
}

#[test]
fn incomplete_icarus_and_explicit_only_tools_cannot_satisfy_auto() {
    let i = Install::new();
    i.tool("zams-celox-cosim", "");
    i.tool("bin/verilator", "");
    for compiler in [false, true] {
        if compiler {
            i.tool("bin/iverilog", "");
        }
        let error = i.run(&["--sv", "sar.sv"]);
        for text in [
            "COSIM-BACKEND-MISSING",
            "0.11.8",
            "iverilog",
            "vvp",
            "install",
        ] {
            assert!(error.contains(text), "{error}");
        }
        assert!(i.calls().is_empty());
    }
    for args in [
        &["--sv", "sar.sv", "--digital-bin", "missing"][..],
        &["--veryl", "core.veryl", "--digital-bin", "missing"],
        &[
            "--sv",
            "sar.sv",
            "--digital-backend",
            "xezim",
            "--digital-bin",
            "missing",
        ],
    ] {
        let error = i.run(args);
        assert!(error.contains("COSIM-RUNNER-MISSING"), "{error}");
        assert!(!error.contains("COSIM-BACKEND-MISSING"), "{error}");
    }
}

#[test]
fn explicit_sv_choices_bypass_discovery() {
    let i = Install::new();
    i.xezim("zams-xezim", "0.11.8");
    i.icarus();
    i.tool("bin/verilator", "");
    i.tool("zams-celox-cosim", "");
    for (backend, call) in [
        ("icarus", "bin/iverilog -g2012"),
        ("verilator", "bin/verilator --cc"),
        ("celox", "zams-celox-cosim --protocol"),
        ("xezim", "zams-xezim --compile"),
    ] {
        let error = i.run(&["--sv", "sar.sv", "--digital-backend", backend]);
        assert!(!error.contains("auto-selected"), "{error}");
        assert_eq!(i.calls().trim(), call, "{error}");
    }
}

#[test]
fn veryl_and_mixed_use_only_their_controller() {
    let i = Install::new();
    i.xezim("zams-xezim", "0.11.8");
    i.icarus();
    for (name, args) in [
        ("veryl", &["--veryl", "core.veryl"][..]),
        ("celox", &["--veryl", "core.veryl", "-f", "rtl.f"]),
    ] {
        let error = i.run(args);
        assert!(
            error.contains("COSIM-BACKEND-MISSING") && error.contains(name),
            "{error}"
        );
        assert!(i.calls().is_empty());
        for (runner, extra, version) in [
            (format!("bin/{name}-cosim"), &[][..], 4),
            (
                format!("zams-{name}-cosim"),
                &["--digital-backend", "auto"],
                4,
            ),
        ] {
            i.tool(&runner, &format!(r#"if [ "$1" = --protocol ]; then echo ZAMS_COSIM_RUNNER_V{version}; exit 0; fi"#));
            let error = i.run(&[args, extra].concat());
            assert!(
                error.contains(&format!("auto-selected {name} (protocol v{version})")),
                "{error}"
            );
            assert_eq!(
                i.calls(),
                format!("{runner} --protocol\n{runner} -s\n"),
                "{error}"
            );
        }
    }
}

#[test]
fn one_fs_uses_portable_norton_ports_before_vpi_launch() {
    let i = Install::new();
    i.xezim("zams-xezim", "0.11.8");
    fs::write(i.0.join("sar.cir"), "pad\nRp pad 0 4\n.tran 1p 12p\n.end\n").unwrap();
    fs::write(
        i.0.join("map.json"),
        r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad"}]}}}"#,
    )
    .unwrap();
    // A struct-valued conditional is legal only for the native representation.
    fs::write(
        i.0.join("sar.sv"),
        r#"import zams_norton_pkg::*;
module sar(inout norton_net pad);
    reg en = 1;
    assign pad = en ? norton_thv(1,1.0,4.0) : norton_isrc(0,0.0);
endmodule"#,
    )
    .unwrap();
    let error = i.run(&["--sv", "sar.sv", "--tick", "1fs", "--sync", "auto"]);
    assert!(
        error.contains("COSIM-BACKEND-MISSING") && error.contains("portable_udn"),
        "{error}"
    );
    assert!(i.calls().is_empty());
    i.icarus();
    for key in ["io_udn", "acmi"] {
        fs::write(
            i.0.join("map.json"),
            format!(r#"{{"schema_version":3,"structure":{{"ports":{{"{key}":[{{"port":"pad","node":"pad"}}]}}}}}}"#),
        )
        .unwrap();
        let error = i.run(&[
            "--sv",
            "sar.sv",
            "--tick",
            "1fs",
            "--sync",
            "auto",
            "--digital-backend",
            "auto",
        ]);
        assert!(error.contains("COSIM-UDN-TERNARY"), "{error}");
        assert_eq!(i.calls(), "bin/iverilog -V\n");
    }
    fs::write(
        i.0.join("map.json"),
        r#"{"schema_version":3,"structure":{"portable_udn":true,"ports":{"io_udn":[{"port":"pad","node":"pad"}]}}}"#,
    )
    .unwrap();
    let error = i.run(&["-f", "rtl.f", "--tick", "1fs", "--sync", "vpi"]);
    assert!(error.contains("COSIM-UDN-TERNARY"), "{error}");
    assert_eq!(i.calls(), "zams-xezim -V\n");
}
