//! Released logic pins must supply their own DC path before the first HDL drive.
use std::{fs, io::Cursor, process::Command};
use zams_cli::zwf::Reader;

#[path = "../support/test_dir.rs"]
mod test_dir;

struct Run {
    stdout: String,
    wave: Reader<Cursor<Vec<u8>>>,
}

impl Run {
    fn column(&mut self, label: &str) -> Vec<f64> {
        let index = self.wave.labels().iter().position(|l| l == label).unwrap();
        self.wave.samples(index, 0..self.wave.rows()).unwrap()
    }
}

fn cosim(deck: &str, sv: &str, top: &str, map: &str) -> Result<Run, String> {
    let dir = test_dir::create("released logic");
    fs::write(dir.join("dut.cir"), deck).unwrap();
    fs::write(dir.join("dut.sv"), sv).unwrap();
    fs::write(dir.join("map.json"), map).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args([
            "cosim",
            "--netlist",
            "dut.cir",
            "--sv",
            "dut.sv",
            "--top",
            top,
            "--connect",
            "map.json",
            "--digital-backend",
            "icarus",
            "--digital-bin",
            "iverilog",
            "--wave-grid",
            "uniform",
        ])
        .output()
        .unwrap();
    let wave = fs::read(dir.join("cosim.zwf"));
    fs::remove_dir_all(dir).unwrap();
    if !output.status.success() {
        return Err(String::from_utf8_lossy(&output.stderr).into_owned());
    }
    Ok(Run {
        stdout: String::from_utf8(output.stdout).unwrap(),
        wave: Reader::open(Cursor::new(wave.unwrap())).unwrap(),
    })
}

#[test]
fn sar_without_dac_bleeders_solves_dc_and_converts_to_101() {
    let deck = include_str!("../cosim/sar.cir").replace("R0 b0 0 1G\nR1 b1 0 1G\nR2 b2 0 1G\n", "");
    assert!(!deck.contains("1G"));
    let mut run = cosim(
        &deck,
        include_str!("../cosim/sar.sv"),
        "sar",
        include_str!("../cosim/map.json"),
    )
    .unwrap();
    assert!(
        run.stdout.lines().any(|l| l == "SAR code 101"),
        "{}",
        run.stdout
    );
    for (bit, expected) in [1., 0., 1.].into_iter().enumerate() {
        assert_eq!(
            run.column(&format!("d(trial[{bit}])")).last(),
            Some(&expected)
        );
    }
}

const CAP: &str = "Capacitor-only pad
Vdd dd 0 1
Cload pad 0 2f
.tran 0.1p 8p
.end";
const DRIVER: &str = "`timescale 1ps/1ps
module dut(output reg q);
  initial begin q = 1'bz; #2 q = 1; end
endmodule";
const MAP: &str = r#"{"schema_version":3,"structure":{"settings":{"vdd":"dd"},"ports":{"d2a":[{"port":"q","node":"pad"}]}}}"#;

#[test]
fn capacitor_only_pad_starts_released_then_charges() {
    let mut run = cosim(CAP, DRIVER, "dut", MAP).unwrap();
    assert_eq!(run.column("d(q)")[0], 3.); // Z
    let pad = run.column("v(pad)");
    assert!(pad[0].abs() < 1e-9, "{pad:?}");
    assert!((pad.last().unwrap() - 1.).abs() < 1e-6, "{pad:?}");
}

#[test]
fn released_pad_returns_to_local_vss_through_one_gigohm() {
    // Inject 0.2 nA into the pad. Its only DC return is the default rz.
    let deck = CAP.replace("Cload", "Vss ss 0 0.25\nIbias 0 pad 0.2n\nCload");
    let map = MAP.replace(r#""vdd""#, r#""vss":"ss","vdd""#);
    let mut run = cosim(&deck, DRIVER, "dut", &map).unwrap();
    let pad = run.column("v(pad)");
    assert!((pad[0] - 0.45).abs() < 1e-8, "{pad:?}");
}

#[test]
fn shared_pad_has_two_released_paths_in_parallel() {
    let deck = CAP.replace("Cload", "Ibias 0 pad 0.2n\nCload");
    let mut run = cosim(
        &deck,
        "module dut(output wire a, b); assign a = 1'bz; assign b = 1'bz; endmodule",
        "dut",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"dd"},"ports":{"d2a":[{"port":"a","node":"pad"},{"port":"b","node":"pad"}]}}}"#,
    )
    .unwrap();
    let pad = run.column("v(pad)");
    // 0.2 nA through two 1 GOhm paths.
    assert!((pad[0] - 0.1).abs() < 1e-8, "{pad:?}");
}

#[test]
fn misspelled_connect_node_is_still_rejected() {
    let error = cosim(CAP, DRIVER, "dut", &MAP.replace("pad", "paad"))
        .err()
        .expect("accepted a nonexistent pad");
    assert!(
        error.contains("unknown analog node") && error.contains("paad"),
        "{error}"
    );
}
