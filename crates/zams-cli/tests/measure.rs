//! End-to-end measurement checks on small, deterministic decks.
use std::{fs, process::Command};

#[path = "support/test_dir.rs"]
mod test_dir;

fn run(analysis: &str, deck: &str) -> std::process::Output {
    let dir = test_dir::create("zams-measure");
    fs::write(dir.join("input.sp"), deck).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args([analysis, "--netlist", "input.sp", "--probe", "v(out)"])
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    output
}

#[test]
fn descending_dc_sweep_interpolates_and_clips_between_samples() {
    let output = run(
        "dc",
        "Half-voltage divider
Vdrive in 0 0
R1 in out 1k
R2 out 0 1k
.dc Vdrive 2 0 -1
.meas dc hit find v(out) when v(in)=1.25 fall=1
.meas dc slope deriv v(out) at=0.75
.meas dc mean avg v(out) from=0.25 to=1.25
.end
",
    );
    let log = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{log}");
    // The sweep runs backwards, but dV(out)/dVdrive stays positive.
    for (name, expected) in [("hit", 0.625), ("slope", 0.5), ("mean", 0.375)] {
        let prefix = format!("{name} = ");
        let values: Vec<f64> = log
            .lines()
            .filter_map(|line| line.strip_prefix(&prefix))
            .map(|value| value.parse().unwrap())
            .collect();
        assert_eq!(values.len(), 1, "{log}");
        assert!((values[0] - expected).abs() < 1e-10, "{log}");
    }
}

#[test]
fn delay_reports_only_the_missing_target_crossing() {
    let output = run(
        "tran",
        "Single ramp
V1 out 0 PWL(0 0 10n 1)
R1 out 0 1k
.tran 1n 10n
.meas tran lag trig v(out) val=0.25 rise=1 targ v(out) val=0.75 rise=2
.end
",
    );
    let log = String::from_utf8(output.stderr).unwrap();
    assert!(!output.status.success(), "{log}");
    let error = log
        .lines()
        .find(|line| line.contains("measurement lag did not resolve"))
        .unwrap_or_else(|| panic!("{log}"));
    assert!(error.contains("TARG") && !error.contains("TRIG"), "{log}");
    assert!(
        error.contains("RISE=2") && error.contains("only 1 matching crossing"),
        "{log}"
    );
    assert!(!log.contains("lag = "), "{log}");
}
