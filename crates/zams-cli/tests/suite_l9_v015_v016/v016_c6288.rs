// SPDX-License-Identifier: Apache-2.0
//! Exercise the generated transistor deck through the native OP command.
#![forbid(unsafe_code)]
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, path::Path, process::Command};

fn product(width: u32, a: u32, b: u32) {
    let dir = test_dir::create("c6288");
    let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/gen_c6288.py");
    let generated = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .arg(script)
        .args([
            "--bits",
            &width.to_string(),
            "--a",
            &format!("{a:#x}"),
            "--b",
            &format!("{b:#x}"),
        ])
        .output()
        .unwrap();
    assert!(
        generated.status.success(),
        "{}",
        String::from_utf8_lossy(&generated.stderr)
    );
    let deck = String::from_utf8(generated.stdout).unwrap();
    if width == 16 {
        // Each gate has a first PMOS, including the tied-input inverters.
        let gates = deck
            .lines()
            .filter(|l| l.starts_with("Mp") && l.split_whitespace().next().unwrap().ends_with('a'))
            .count();
        assert!(gates >= 2400, "{gates} gates");
    }
    fs::write(dir.join("array.sp"), deck).unwrap();
    let solve = |threads: &str| {
        let run = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .env_remove("ZAMS_NGSPICE_COMPAT")
            .args(["op", "array.sp", "--threads", threads])
            .output()
            .unwrap();
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        let csv = String::from_utf8(run.stdout).unwrap();
        let mut lines = csv.lines();
        let header = lines.next().unwrap();
        let values: Vec<f64> = lines
            .next()
            .unwrap()
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect();
        assert!(lines.next().is_none());
        assert_eq!(header.split(',').count(), values.len());
        assert!(values.iter().all(|v| v.is_finite()));
        let mut word = 0u32;
        for i in 0..2 * width {
            let pin = format!("v(p{i})");
            let index = header.split(',').position(|name| name == pin).unwrap();
            let voltage = values[index];
            assert!(
                voltage.abs().min((1.8 - voltage).abs()) < 1e-5,
                "{pin} at {voltage} V"
            );
            if voltage > 0.9 {
                word |= 1 << i;
            }
        }
        assert_eq!(word, a * b, "{a:#x} * {b:#x} on {threads} threads");
        eprintln!(
            "{a:#x} * {b:#x} = {word:#x}, {threads}T, {} OP values",
            values.len()
        );
        (
            header.to_owned(),
            values.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
        )
    };
    let (header, expected) = solve("1");
    for threads in ["4", "8"] {
        let (names, actual) = solve(threads);
        assert_eq!(names, header);
        for ((key, reference), value) in header.split(',').zip(&expected).zip(actual) {
            assert_eq!(*reference, value, "{key} differs on {threads} threads");
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn four_bit_cmos_array_smoke() {
    for (a, b) in [(0, 0), (15, 15), (11, 6)] {
        product(4, a, b);
    }
}

#[test]
#[cfg_attr(debug_assertions, ignore = "full array runs in release mode")]
fn sixteen_bit_cmos_array_zero_ulp() {
    for (a, b) in [(0xffff, 0xffff), (0xbeef, 0x1234)] {
        product(16, a, b);
    }
}
