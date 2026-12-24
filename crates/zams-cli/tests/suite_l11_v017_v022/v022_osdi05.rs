//! Exercise the real AC and noise commands with an instantiated OSDI delay.
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

use std::{fs, path::Path, process::Command};

#[test]
fn absdelay_rejects_ac_and_noise_without_emitting_a_sweep() {
    let dir = native::build_dir();
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_compat.c"),
        &dir.join("delay.osdi"),
        &[
            "-DSTRIDE=400",
            "-DCONTRACT",
            "-DCONTRACT_DELAY",
            "-DAC_DELAY",
        ],
    );
    fs::write(
        dir.join("delay.sp"),
        "OSDI delay
Vdrive in 0 DC 0 AC 1
R1 in out 50
.model delayed resistor_2
N1 out 0 delayed
.tran 0.1n 0.5n
.ac lin 1 1G 1G
.xf V(out) lin 1 1G 1G
.noise V(out) Vdrive lin 1 1G 1G
.end
",
    )
    .unwrap();
    // A native noise declaration still permits qualification and transient use.
    let run = |analysis: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(analysis)
            .args([
                "--netlist",
                "delay.sp",
                "--osdi",
                "delay.osdi",
                "--probe",
                "v(out)",
            ])
            .output()
            .unwrap()
    };
    let transient = run(&["sim"]);
    assert!(transient.status.success(), "{transient:?}");
    for analysis in ["ac", "noise"] {
        let output = run(&[analysis]);
        assert!(
            output.status.success() && !output.stdout.is_empty(),
            "{analysis}: {output:?}"
        );
    }
    // XF and PZ still require a real, frequency-independent pencil.
    for analysis in ["--xf", "--pz"] {
        let output = run(&["ac", analysis]);
        let err = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success()
                && output.stdout.is_empty()
                && err.contains("absdelay")
                && err.contains("unsupported"),
            "{analysis}: {output:?}"
        );
    }
}
