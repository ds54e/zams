// SPDX-License-Identifier: Apache-2.0
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;

use json::Json;
use std::{path::Path, process::Command};

fn harness(args: &[&str]) -> Json {
    let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/fuzz/diff_fuzz.py");
    let output = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .arg(script)
        .args(args)
        .output()
        .expect("run differential fuzz harness with Python 3");
    assert!(
        output.status.success() && output.stderr.is_empty(),
        "{args:?} failed: {output:?}"
    );
    json::parse(std::str::from_utf8(&output.stdout).unwrap())
}

#[test]
fn offline_finite_and_bit_exact_across_threads() {
    assert!(matches!(harness(&["--self-test"])["self_test"], Json::True));

    // Each pass requires finite RAW data and identical 1T/4T binary64 samples.
    let report = harness(&[
        "--zams-only",
        "--zams-bin",
        env!("CARGO_BIN_EXE_zams"),
        "--seed",
        "20261221",
        "--count",
        "20",
    ]);
    assert!(matches!(report["ngspice"], Json::False));
    assert_eq!(report["panics"].number(), 0.0);
    assert_eq!(report["mismatches"].number(), 0.0);
    assert_eq!(report["passed"].number(), 20.0);
}
