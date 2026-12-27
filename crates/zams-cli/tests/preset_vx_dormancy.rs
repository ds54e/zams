//! End-to-end transient preset checks. No external PDK for the parser,
//! guard or BASE0 trajectory checks. The native test uses the local bundle.
#[allow(dead_code)]
#[path = "../../zams-osdi/tests/support/native.rs"]
mod fixture;
#[path = "../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;

use std::fmt::Write;
use std::fs;
use std::path::Path;
use std::process::{Command, Output};

const CAPACITORS: &str = "Capacitive charge redistribution
Vref ref 0 1.2
Vclk dac 0 PULSE(0 1.2 2n 1n 1n 3n 9n)
Rsw ref hold 2k
Csample hold 0 2p
Cdac dac hold 200f
.tran 100p 18n 0 50p
.save v(hold) v(dac)
.end
";

fn run(dir: &Path, preset: &str, threads: usize, extra: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(dir)
        .args([
            "sim",
            "--netlist",
            "dut.sp",
            "--profile",
            "--preset",
            preset,
            "--threads",
        ])
        .arg(threads.to_string())
        .args(extra)
        .output()
        .unwrap()
}

fn field<'a>(log: &'a str, key: &str) -> &'a str {
    log.split_whitespace()
        .find_map(|s| s.strip_prefix(key))
        .unwrap_or_else(|| panic!("missing {key} in {log}"))
}

fn success(out: Output) -> (String, String) {
    let log = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "{log}");
    (String::from_utf8(out.stdout).unwrap(), log)
}

#[test]
fn legacy_trajectories_match_base0_and_vx_is_explicit() {
    let dir = fixture::build_dir();
    fs::write(dir.join("dut.sp"), CAPACITORS).unwrap();
    // Complete accepted-state hashes from 5d02241e on this deterministic
    // linear deck. No reliance on text precision or an installed reference.
    for (preset, expected) in [
        ("cx", "62ac125ea4ee4bcb"),
        ("ax", "c6e2c266f92ac3f2"),
        ("mx", "abeca3f434e31b16"),
    ] {
        let (_, log) = success(run(&dir, preset, 1, &[]));
        assert_eq!(field(&log, "trajectory_hash="), expected, "{preset}");
        assert!(!log.contains("profile vx "));
    }
    let (a, log) = success(run(&dir, "vx", 1, &[]));
    assert_eq!(field(&log, "dormant_evals="), "0");
    assert_eq!(a, success(run(&dir, "mx", 1, &[])).0);
    let alias = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(["dut.sp", "--preset", "vx", "-o", "out.csv"])
        .output()
        .unwrap();
    success(alias);
    assert_eq!(fs::read_to_string(dir.join("out.csv")).unwrap(), a);
}

#[test]
fn vx_rejects_incompatible_flags_and_deck_noise() {
    let dir = fixture::build_dir();
    fs::write(dir.join("dut.sp"), CAPACITORS).unwrap();
    for args in [
        ["--tral", "on"],
        ["--reduced-newton", "off"],
        ["--noise-fmax", "1G"],
        ["--save-state", "state.bin"],
        ["--restart", "missing"],
        ["--clock-period", "9n"],
    ] {
        let out = run(&dir, "vx", 1, &args);
        let msg = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && msg.contains("--preset vx"),
            "{args:?} {msg}"
        );
    }
    fs::write(
        dir.join("dut.sp"),
        CAPACITORS.replace(".end", ".trannoise fmax=1G seed=12\n.end"),
    )
    .unwrap();
    let out = run(&dir, "vx", 1, &[]);
    let msg = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && msg.contains("transient noise"),
        "{msg}"
    );
    assert!(!dir.join("state.bin").exists());
}

#[test]
fn bsim4_clocked_plates_are_accurate_and_worker_invariant() {
    let lib = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !lib.is_file() {
        eprintln!("optional native test needs {}", lib.display());
        return;
    }
    let dir = fixture::build_dir();
    let mut deck = String::from(
        "Clocked logic driving two capacitor plates
.model nch bsim4_ecl type=1
.model pch bsim4_ecl type=-1
Vdd dd 0 1.2
Vclk clk 0 PULSE(0 1.2 200p 200p 200p 450p 1400p)
Vsel sel 0 PULSE(1.2 0 650p 200p 200p 300p 1500p)
C0 out0 top 80f
C1 out1 top 40f
Cpar top 0 120f
Roff top 0 1e24
.tran 5p 2.8n 0 1p
.save v(out0) v(out1) v(top) v(out72)
",
    );
    // More than eight 16-lane batches, including tied pins, a shared
    // supply and an unselected cell. The bleed fixes DC with a 2.4e11 s time constant.
    for i in 0..80 {
        let gate = match i % 20 {
            0 => "clk",
            1 => "sel",
            k if k % 2 == 0 => "dd",
            _ => "0",
        };
        writeln!(deck,"Nn{i} out{i} {gate} 0 0 nch w=1u l=0.5u\nNp{i} out{i} {gate} dd dd pch w=2u l=0.5u\nC{} out{i} 0 {}f", i+10,70+i).unwrap();
    }
    deck.push_str(".end\n");
    fs::write(dir.join("dut.sp"), deck).unwrap();
    let simulate = |p, n| success(run(&dir, p, n, &["--osdi", lib.to_str().unwrap()]));
    let (wave, log) = simulate("vx", 1);
    assert!(
        field(&log, "dormant_evals=").parse::<u64>().unwrap() > 0,
        "{log}"
    );
    assert!(
        field(&log, "wake_events=").parse::<u64>().unwrap() > 0,
        "{log}"
    );
    for n in [2, 4, 8] {
        let (other, profile) = simulate("vx", n);
        assert_eq!(
            field(&profile, "trajectory_hash="),
            field(&log, "trajectory_hash=")
        );
        assert_eq!(wave, other);
    }
    let samples = |s: &str| {
        s.lines()
            .skip(1)
            .map(|row| {
                row.split(',')
                    .map(|v| v.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let actual = samples(&wave);
    assert_eq!(actual.len(), 560);
    assert!(actual.iter().any(|r| r[1] < 0.2) && actual.iter().any(|r| r[1] > 1.1));
    // Check charge on the floating common plate through both sets of
    // transitions. Its physical leakage over 2.8 ns is below 1e-32 C.
    let plate = |row: &[f64]| (240. * row[3] - 80. * row[1] - 40. * row[2]) * 1e-15;
    let initial = plate(&actual[0]);
    assert!(initial.abs() > 90e-15);
    for row in &actual {
        assert!((plate(row) - initial).abs() <= 128. * f64::EPSILON * initial.abs());
    }
    for preset in ["cx", "mx"] {
        let reference = samples(&simulate(preset, 1).0);
        assert_eq!(actual.len(), reference.len());
        for (row, want) in actual.iter().zip(reference) {
            assert_eq!(row[0].to_bits(), want[0].to_bits());
            for i in 1..5 {
                assert!((row[i] - want[i]).abs() < 1e-3, "{preset} {row:?} {want:?}");
                assert_eq!(row[i] > 0.6, want[i] > 0.6);
            }
        }
    }
}
