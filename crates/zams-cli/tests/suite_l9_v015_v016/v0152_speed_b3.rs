//! Transient preset regressions for ringing control and native device defaults.
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod fixture;
#[path = "../../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;

use std::{fmt::Write, fs, path::Path, process::Command};

fn run(dir: &Path, args: &[&str]) -> (String, String) {
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(dir)
        .args([
            "sim",
            "--netlist",
            "dut.sp",
            "--profile",
            "--probe",
            "v(out0)",
        ])
        .args(args)
        .output()
        .unwrap();
    let log = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{args:?} {log}");
    (String::from_utf8(output.stdout).unwrap(), log)
}

fn field<'a>(log: &'a str, key: &str) -> &'a str {
    log.split_whitespace()
        .find_map(|s| s.strip_prefix(key))
        .unwrap_or_else(|| panic!("missing {key} in {log}"))
}

fn loads(dir: &Path) -> String {
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    fixture::compile(&source, &dir.join("load.osdi"), &[]);
    let mut deck = String::from(
        "Diode clamps with OSDI loads
pre_osdi ./load.osdi
.model load resistor
.model clamp d(is=1e-14)
Vin in 0 PWL(0 0 200p 0 500p 1 2n 1 2.3n 0)
.tran 10p 4n 0 2p
",
    );
    for i in 0..64 {
        writeln!(
            deck,
            "N{i} in out{i} load\nD{i} out{i} 0 clamp\nC{i} out{i} 0 {}f",
            150 + i
        )
        .unwrap();
    }
    deck
}

#[test]
fn mx_generic_osdi_uses_latency_and_matches_tight_cx_across_workers() {
    let dir = fixture::build_dir();
    fs::write(dir.join("dut.sp"), loads(&dir)).unwrap();
    let (mx, log) = run(&dir, &["--preset", "mx", "--threads", "1"]);
    assert_eq!(field(&log, "chord_depth="), "1");
    assert_eq!(field(&log, "tral_enabled="), "true");
    assert!(field(&log, "latent_hits=").parse::<u64>().unwrap() > 0);
    let (parallel, other) = run(&dir, &["--preset", "mx", "--threads", "4"]);
    assert_eq!(field(&log, "threads="), "1");
    assert_eq!(field(&other, "threads="), "4");
    assert_eq!(parallel, mx);
    assert_eq!(
        field(&log, "trajectory_hash="),
        field(&other, "trajectory_hash=")
    );

    let (cx, _) = run(
        &dir,
        &["--preset", "cx", "--reltol", "1e-7", "--tral", "off"],
    );
    let samples = |csv: &str| {
        csv.lines()
            .skip(1)
            .map(|row| {
                let (t, v) = row.split_once(',').unwrap();
                (t.parse::<f64>().unwrap(), v.parse::<f64>().unwrap())
            })
            .collect::<Vec<_>>()
    };
    let (actual, reference) = (samples(&mx), samples(&cx));
    assert_eq!(actual.len(), 400);
    assert_eq!(actual.len(), reference.len());
    assert!(actual.iter().any(|&(_, v)| v > 0.5));
    assert!(actual.last().unwrap().1 < 0.01);
    for ((t, v), (time, expected)) in actual.into_iter().zip(reference) {
        assert_eq!(t, time);
        assert!(
            (v - expected).abs() < 2.5e-4,
            "at {t:e} s: {v} vs {expected}"
        );
    }
}

#[test]
fn explicit_tral_off_overrides_mx_latency() {
    let dir = fixture::build_dir();
    fs::write(dir.join("dut.sp"), loads(&dir)).unwrap();
    let (_, log) = run(&dir, &["--tral", "off", "--preset", "mx"]);
    assert_eq!(field(&log, "tral_enabled="), "false");
    assert_eq!(field(&log, "latent_hits="), "0");
    assert_eq!(field(&log, "chord_depth="), "1");
}

#[test]
fn mx_requires_an_instantiated_bsim4_adapter_and_honors_tral_on() {
    let lib = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !lib.is_file() {
        eprintln!("skipping optional BSIM4 check, missing {}", lib.display());
        return;
    }
    let dir = fixture::build_dir();
    let mut deck = loads(&dir);
    writeln!(
        deck,
        "pre_osdi \"{}\"\n.model nch bsim4_ecl type=1",
        lib.to_string_lossy().replace('\\', "/")
    )
    .unwrap();
    let path = dir.join("dut.sp");
    fs::write(&path, &deck).unwrap();
    let (_, unused) = run(&dir, &["--preset", "mx"]);
    assert_eq!(field(&unused, "tral_enabled="), "true");
    assert_eq!(field(&unused, "chord_depth="), "1");

    deck.push_str("Nmos out0 in 0 0 nch w=1u l=0.5u\n");
    fs::write(path, deck).unwrap();
    let (wave, mixed) = run(&dir, &["--preset", "mx"]);
    assert_eq!(field(&mixed, "tral_enabled="), "false");
    assert_eq!(field(&mixed, "chord_depth="), "2");
    let (legacy, explicit) = run(&dir, &["--preset", "mx", "--tral", "off"]);
    assert_eq!(wave, legacy);
    assert_eq!(
        field(&mixed, "trajectory_hash="),
        field(&explicit, "trajectory_hash=")
    );
    let (_, explicit) = run(&dir, &["--preset", "mx", "--tral", "on"]);
    assert_eq!(field(&explicit, "tral_enabled="), "true");
    assert_eq!(field(&explicit, "chord_depth="), "2");
}

// The fast wire poles trigger ringing probes during the switching edges.
// Keep the v0.15.1 step counts and the canonical trajectory hashes on x86-64 Linux with glibc.
const STIFF_CHAIN: &str = "Stiff RC inverter chain
.model n nmos(level=1 vto=0.5 kp=200u lambda=0.05)
.model p pmos(level=1 vto=-0.5 kp=80u lambda=0.05)
Vdd vdd 0 1.8
V1 in 0 PULSE(0 1.8 0.5n 50p 50p 4n 9n)
Rs vdd vi 0.5
Cdec vi 0 200f
MP0 mid in vi vdd p w=20u l=0.18u
MN0 mid in 0 0 n w=10u l=0.18u
Rw0 mid w0 1
Cw0 w0 0 10f
Cl0 mid 0 10f
MP1 out0 mid vi vdd p w=20u l=0.18u
MN1 out0 mid 0 0 n w=10u l=0.18u
Rw1 out0 w1 1
Cw1 w1 0 10f
Cl1 out0 0 10f
.tran 20p 9n
.end
";

fn check_stiff_chain(args: &[&str], steps: &str, digest: &str, limit: f64) {
    let dir = fixture::build_dir();
    let path = dir.join("dut.sp");
    fs::write(&path, STIFF_CHAIN).unwrap();
    let simulate = |threads| run(&dir, &[args, &["--threads", threads]].concat());
    let (wave, log) = simulate("1");
    assert_eq!(field(&log, "accepted="), steps);
    let hash = field(&log, "trajectory_hash=");
    if cfg!(all(
        target_os = "linux",
        target_arch = "x86_64",
        target_env = "gnu"
    )) {
        assert_eq!(hash, digest);
    }
    for workers in ["4", "20"] {
        let (parallel, log) = simulate(workers);
        assert_eq!(field(&log, "accepted="), steps);
        assert_eq!(field(&log, "trajectory_hash="), hash);
        assert_eq!(parallel, wave);
    }

    fs::write(
        path,
        STIFF_CHAIN.replace(".tran 20p 9n", ".tran 20p 9n 0 1p"),
    )
    .unwrap();
    let (reference, _) = run(&dir, &["--reltol", "1e-6"]);
    assert_eq!(wave.lines().count(), 451);
    assert_eq!(wave.lines().count(), reference.lines().count());
    for (sample, expected) in wave.lines().zip(reference.lines()).skip(1) {
        let (t, v) = sample.split_once(',').unwrap();
        let (time, target) = expected.split_once(',').unwrap();
        assert_eq!(t, time);
        let error = (v.parse::<f64>().unwrap() - target.parse::<f64>().unwrap()).abs();
        assert!(error < limit, "at {t} s: {v} vs {target}");
    }
}

#[test]
fn liberal_cx_preserves_ungated_rc_accuracy() {
    check_stiff_chain(
        // Preserve the original scalar when overriding the LTE budget.
        &["--errpreset", "liberal", "--reltol", "1e-4"],
        "610",
        "f9d4aee6e5fd9768",
        0.0003,
    );
}

#[test]
fn moderate_mx_preserves_ungated_rc_trajectory() {
    // The preset owns chord depth. Exercise explicit TRAL off and the preset default.
    // v0.37.0 V37-3/V37-12: re-pin fixed-order LU and voltage-offset refinement.
    // Both retain 300 accepted steps, 1T/4T/20T parity and max error 1.335428e-3.
    let mx = [
        "--preset",
        "mx",
        "--errpreset",
        "moderate",
        "--reltol",
        "2.5e-4",
    ];
    check_stiff_chain(
        &[&mx[..], &["--tral", "off"]].concat(),
        "300",
        "0f01d14483532e92",
        0.0015,
    );
    check_stiff_chain(&mx, "300", "0f01d14483532e92", 0.0015);
}
