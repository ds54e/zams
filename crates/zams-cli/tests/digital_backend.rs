//! Exercise backend selection and the pin protocol through the installed CLI.
#![cfg(unix)]

use std::{
    fs,
    os::unix::fs::symlink,
    path::{Path, PathBuf},
    process::{Command, Output},
    time::{SystemTime, UNIX_EPOCH},
};

#[path = "support/executable.rs"]
mod executable;

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!("sv backend-{}-{stamp}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        Self(dir)
    }

    fn executable(&self, name: &str, script: &str) -> PathBuf {
        let path = self.0.join(name);
        executable::write(&path, script).unwrap();
        path
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn cli(mode: &str) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(env!("CARGO_MANIFEST_DIR")).arg(mode);
    for key in [
        "ZAMS_DIGITAL_BIN",
        "SV_BIN",
        "ZAMS_SV_BACKEND",
        "XEZIM_SV_BACKEND",
        "ZAMS_SV_BIN",
        "XEZIM_SV_BIN",
        "XEZIM_BIN",
    ] {
        cmd.env_remove(key);
    }
    if matches!(mode, "rerun" | "forall") {
        cmd.args([
            "--netlist",
            "tests/forall/rounding.sp",
            "--rail",
            "vdd",
            "--inputs",
            "pin",
            "--output",
            "cmp",
            "--threshold",
            "0.75",
        ]);
    }
    cmd
}

fn success(run: Output) -> Output {
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    run
}

#[test]
fn forall_cmd_wrapper_receives_literal_argv_and_matches_icarus() {
    let f = Fixture::new();
    let wrapper = f.executable(
        "wrapper ; $HOME",
        r#"#!/bin/sh
set -eu
iverilog -g2012 -o "$IMAGE" "$@"
exec vvp -n "$IMAGE"
"#,
    );
    let source = f.0.join("controller $(false).sv");
    fs::copy("tests/forall/rounding.sv", &source).unwrap();
    let run = |backend: &[&str]| {
        success(
            cli("forall")
                .args(["--bits", "1", "--sv"])
                .arg(&source)
                .env("IMAGE", f.0.join("controller.vvp"))
                .args(backend)
                .output()
                .unwrap(),
        )
        .stdout
    };
    let expected = run(&[]);
    assert_eq!(run(&["--sv-backend", "icarus"]), expected);
    assert_eq!(
        run(&["--sv-backend", "cmd", "--sv-bin", wrapper.to_str().unwrap()]),
        expected
    );
}

#[test]
fn rerun_accepts_both_pin_prefixes_and_prefers_zams_settings() {
    let f = Fixture::new();
    let wrapper = f.executable(
        "pins wrapper",
        r#"#!/bin/sh
set -eu
for tick in 0 1000; do
    echo "ZAMS_PINS $tick 0"
    read -r reply
    test "$reply" = 0
done
"#,
    );
    let out = success(
        cli("rerun")
            .args(["--verify-cold", "base.sv", "edit.sv"])
            .env("ZAMS_SV_BACKEND", "cmd")
            .env("ZAMS_SV_BIN", &wrapper)
            .env("XEZIM_SV_BACKEND", "invalid")
            .env("XEZIM_SV_BIN", "missing-wrapper")
            .output()
            .unwrap(),
    );
    assert!(String::from_utf8_lossy(&out.stderr).contains("cold_exact=true"));
    assert!(out.stdout.is_empty());
}

#[test]
fn legacy_xezim_aliases_select_and_launch_xezim() {
    let f = Fixture::new();
    let wrapper = f.executable(
        "legacy xezim",
        r#"#!/bin/sh
set -eu
test "$1" = --error-exit
test -n "$XEZIM_COV_DB"
echo 'ZAMS_PINS 0 0'
read -r reply
test "$reply" = 0
"#,
    );
    for flag in [true, false] {
        let mut cmd = cli("rerun");
        if flag {
            cmd.arg("--xezim-bin")
                .arg(&wrapper)
                .env("ZAMS_SV_BACKEND", "icarus");
        } else {
            cmd.env("XEZIM_BIN", &wrapper);
        }
        success(cmd.args(["base.sv", "edit.sv"]).output().unwrap());
    }
}

#[test]
fn unsupported_backends_fail_before_running_the_bench() {
    for mode in ["rescue", "floquet"] {
        for backend in ["cmd", "xezim", "auto", "verilator"] {
            let out = cli(mode)
                .args(["--demo", "--sv-backend", backend])
                .output()
                .unwrap();
            let error = String::from_utf8_lossy(&out.stderr);
            assert!(!out.status.success());
            assert!(
                error.contains(backend) && error.contains("icarus"),
                "{error}"
            );
        }
    }
    let out = cli("rerun")
        .args(["--sv-backend", "cmd", "base.sv", "edit.sv"])
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("cmd backend requires --sv-bin"));
}

#[test]
fn analog_floquet_and_icarus_benches_ignore_ambient_backend_selection() {
    let f = Fixture::new();
    for backend in ["", "cmd", "xezim"] {
        let cli = |mode| {
            let mut cmd = cli(mode);
            cmd.env("ZAMS_SV_BACKEND", backend)
                .env("XEZIM_BIN", "missing-xezim");
            if !backend.is_empty() {
                cmd.env("ZAMS_SV_BIN", "missing-wrapper");
            }
            cmd
        };
        success(
            cli("floquet")
                .args([
                    "--netlist",
                    "examples/floquet_rc.sp",
                    "--period",
                    "1n",
                    "--seam",
                    "x3,x0",
                ])
                .output()
                .unwrap(),
        );
        let ring = cli("floquet")
            .args(["ring", "--osdi-dir"])
            .arg(f.0.join("missing"))
            .output()
            .unwrap();
        assert!(
            !ring.status.success()
                && String::from_utf8_lossy(&ring.stderr).contains("No such file")
        );
        success(
            cli("floquet")
                .args(["dll", "--current-range", "60,260"])
                .output()
                .unwrap(),
        );
        success(
            cli("rescue")
                .args(["--demo", "--out-rtl"])
                .arg(f.0.join("out.sv"))
                .args(["--window", "1", "--vdiff", "0,vin", "--inputs", "0.9"])
                .output()
                .unwrap(),
        );
    }
}

#[test]
fn icarus_override_prefers_sibling_runtime_then_searches_path() {
    let f = Fixture::new();
    let tool = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/forall/icarus_tool.sh");
    let compiler = f.0.join("custom iverilog");
    let sibling = f.0.join("vvp");
    let bin = f.0.join("bin");
    let fallback = bin.join("vvp");
    fs::create_dir(&bin).unwrap();
    for path in [&compiler, &sibling, &fallback] {
        symlink(&tool, path).unwrap();
    }
    let run = |expected: &Path| {
        let out = success(
            cli("forall")
                .args([
                    "--bits",
                    "0",
                    "--sv",
                    "tests/forall/rounding.sv",
                    "--sv-bin",
                ])
                .arg(&compiler)
                .env("ICARUS_TOOL_PATH", std::env::var_os("PATH").unwrap())
                .env("PATH", &bin)
                .output()
                .unwrap(),
        );
        assert!(
            String::from_utf8_lossy(&out.stderr)
                .lines()
                .any(|line| Path::new(line) == expected),
            "{out:?}"
        );
    };
    run(&sibling);
    fs::remove_file(&sibling).unwrap();
    run(&fallback);
}

#[test]
fn forall_checks_result_time_at_femtosecond_precision() {
    let f = Fixture::new();
    let wrapper = f.executable("sim", "#!/bin/sh\necho \"AMS_RESULT $RESULT_FS 2a\"\n");
    for (time, valid) in [(19999, true), (20000, true), (20001, false)] {
        let out = cli("forall")
            .args([
                "--bits",
                "0",
                "--sv",
                "unused.sv",
                "--sv-backend",
                "xezim",
                "--sv-bin",
            ])
            .arg(&wrapper)
            .env("RESULT_FS", time.to_string())
            .output()
            .unwrap();
        assert_eq!(out.status.success(), valid, "{out:?}");
        if valid {
            assert!(String::from_utf8_lossy(&out.stdout).contains(",42,0"));
        } else {
            assert!(String::from_utf8_lossy(&out.stderr).contains("exceeds .tran stop"));
        }
    }
}

#[test]
fn sar_gate_uses_selected_backend_for_command_and_assertion_edits() {
    let f = Fixture::new();
    let fake_cli = f.executable(
        "gate probe",
        r#"#!/usr/bin/env python3
import os, sys
from pathlib import Path
edit = Path(sys.argv[-1])
source = edit.read_text()
assert ("assert property" in source) == (os.environ["SVA"] == "1")
assert ("--xezim-bin" in sys.argv) == (os.environ["EXPLICIT"] == "1")
print(f"rerun {edit} analog_steps=0 cold_exact=true", file=sys.stderr)
for _ in range(2):
    print("SAR 0 1\nSAR 1 1")
"#,
    );
    for (backend, explicit, sva) in [
        ("icarus", false, false),
        ("xezim", false, true),
        ("", false, true),
        ("icarus", true, true),
    ] {
        let mut cmd = Command::new("python3");
        cmd.arg("tests/rerun/sar_gate.py")
            .arg(&fake_cli)
            .arg("--bundle")
            .arg(&f.0)
            .args(["--conversions", "2", "--shard", "3/20"])
            .env("ZAMS_SV_BACKEND", backend)
            .env("XEZIM_BIN", "legacy")
            .env_remove("XEZIM_SV_BACKEND")
            .env_remove("ZAMS_SV_BIN")
            .env_remove("XEZIM_SV_BIN")
            .env("SVA", if sva { "1" } else { "0" })
            .env("EXPLICIT", if explicit { "1" } else { "0" });
        if explicit {
            cmd.args(["--xezim-bin", "explicit-xezim"]);
        }
        success(cmd.output().unwrap());
    }
}
