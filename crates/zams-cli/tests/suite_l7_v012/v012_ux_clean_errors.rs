#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, process::Command};

fn failure(command: &mut Command) -> String {
    let output = command.output().unwrap();
    let error = String::from_utf8(output.stderr).unwrap();
    assert!(
        !output.status.success() && output.stdout.is_empty(),
        "{error}"
    );
    assert!(!error.contains("AMS protocol violation:"), "{error}");
    error
}

#[test]
fn netlist_errors_keep_the_source_and_actionable_detail() {
    let dir = test_dir::create("clean-errors");
    for (card, detail) in [
        (
            "R1 n 0 {missing}",
            "r1 n 0 {missing}: undefined parameter missing",
        ),
        ("D1 n 0 missing", "d1 n 0 missing: unknown model missing"),
        (
            "R1 n 0 1q",
            "r1 n 0 1q: invalid number 1q: unknown SPICE suffix",
        ),
        (".ac lin 0 1 10", "expected a positive integer point count"),
        (".tran 1n", "expected .tran TSTEP TSTOP"),
        (".step param x 1 1 0", "nonzero increment"),
    ] {
        fs::write(
            dir.join("dut.sp"),
            format!("test\nV1 n 0 1\n{card}\n.end\n"),
        )
        .unwrap();
        let error = failure(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&dir)
                .args(["op", "--netlist", "dut.sp"]),
        );
        assert!(
            error.contains("dut.sp:3: ") && error.contains(detail),
            "{card}: {error}"
        );
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn compile_uses_only_the_zams_openvaf_override() {
    let dir = test_dir::create("openvaf-override");
    fs::write(
        dir.join("load.vams"),
        "module load(inout electrical p, n); analog I(p,n) <+ V(p,n) / 1000; endmodule",
    )
    .unwrap();
    // Missing binaries expose the selected path on every platform.
    let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
    command
        .current_dir(&dir)
        .args(["pdk", "compile", "load.vams"])
        .env("ZAMS_OSDI_DIR", dir.join("test-bundle"))
        .env("XEZIM_OPENVAF_BIN", dir.join("legacy-compiler"))
        .env_remove("ZAMS_OPENVAF_BIN");
    for error in [
        failure(&mut command),
        failure(command.env("ZAMS_OPENVAF_BIN", "")),
    ] {
        assert!(
            error.contains("test-bundle") && !error.contains("legacy-compiler"),
            "{error}"
        );
    }
    let error = failure(command.env("ZAMS_OPENVAF_BIN", dir.join("selected-compiler")));
    assert!(error.contains("selected-compiler"), "{error}");
    fs::remove_dir_all(dir).unwrap();
}
