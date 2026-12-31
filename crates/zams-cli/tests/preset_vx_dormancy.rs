//! End-to-end transient checks, including a portable nonlinear OSDI capacitor.
//! Only the additional Berkeley BSIM4 cases need the external model bundle.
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

fn command(dir: &Path, preset: &str, threads: usize, extra: &[&str]) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(dir)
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
        .args(extra);
    cmd
}

fn run(dir: &Path, preset: &str, threads: usize, extra: &[&str]) -> Output {
    command(dir, preset, threads, extra).output().unwrap()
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

fn samples(s: &str) -> Vec<Vec<f64>> {
    s.lines()
        .skip(1)
        .map(|row| {
            row.split(',')
                .map(|v| v.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>()
}

// The control voltage has only linear RC stamps. It must remain on the
// boundary even though neither behavioral law writes its KCL equation.
fn controlled_load(laws: &str) -> String {
    format!(
        "Voltage-controlled load
Vx in 0 PWL(0 0 1n 1 2n 0.2)
Rin in ctl 400
Cctl ctl 0 200f
Rdrive in mid 300
Cmid mid 0 50f
Rout mid out 500
Cout out 0 100f
{laws}
.tran 10p 2n 0 2p
.save v(ctl) v(out)
.end"
    )
}

fn check_ax_live(log: &str) {
    for (name, value) in [
        ("reduced_newton_active=", "true"),
        ("chord_solves=", "0"),
        ("frozen_endpoint_attempts=", "0"),
        ("condense_fallbacks=", "0"),
    ] {
        assert_eq!(field(log, name), value, "{log}");
    }
}

fn compare_wave(actual: &str, reference: &str, tol: f64) {
    let rows = samples(actual);
    let expected = samples(reference);
    assert!(rows.len() > 1);
    assert_eq!(rows.len(), expected.len());
    for (row, want) in rows.iter().zip(expected) {
        assert_eq!(row[0].to_bits(), want[0].to_bits());
        assert_eq!(row.len(), want.len());
        for (&a, &b) in row[1..].iter().zip(&want[1..]) {
            assert!((a - b).abs() < tol, "{row:?} vs {want:?}");
        }
    }
}

#[test]
fn ax_static_qr_varactor_and_read_only_controls() {
    let dir = fixture::build_dir();
    // SKY130 cap_var_lvt-style voltage laws, with a separate RC control.
    let cg = "Cg out 0 Q='100f*(x+0.1*log(cosh((v(ctl)-0.3)/0.2)))'";
    let rg = "Rg out 0 R='1k+200*(1+tanh((v(ctl)-0.16)/0.1))*exp(-abs(v(ctl)/0.28))'";
    for laws in [cg.into(), rg.into(), format!("{cg}\n{rg}")] {
        fs::write(dir.join("dut.sp"), controlled_load(&laws)).unwrap();
        let (serial, log) = success(run(&dir, "ax", 1, &[]));
        check_ax_live(&log);
        assert_eq!(field(&log, "interior_dim="), "1", "{log}");
        let (full, _) = success(run(&dir, "ax", 1, &["--reduced-newton", "off"]));
        compare_wave(&serial, &full, 2e-6);
    }
}

#[test]
fn ax_static_qr_parallel_and_checkpoint_replay_zero_ulp() {
    let dir = fixture::build_dir();
    // Four 128-device worker chunks, plus a partial chunk.
    let mut laws = String::new();
    for i in 0..257 {
        writeln!(
            laws,
            "Cg{i} out 0 Q='0.4f*(x+v(ctl)^2)'\nRg{i} out 0 R='257k+{i}*v(ctl)'"
        )
        .unwrap();
    }
    let deck = controlled_load(&laws).replace(".tran 10p 2n", ".tran 10p 100p");
    fs::write(dir.join("dut.sp"), deck).unwrap();
    let (serial, log) = success(run(
        &dir,
        "ax",
        1,
        &["--save-state", "state.bin", "--save-at", "40p"],
    ));
    check_ax_live(&log);
    let hash = field(&log, "trajectory_hash=");
    assert_ne!(hash, "unavailable");
    let (parallel, other) = success(run(&dir, "ax", 4, &[]));
    assert_eq!(field(&other, "threads="), "4");
    assert_eq!(serial, parallel);
    let (tail, resumed) = success(run(&dir, "ax", 1, &["--restart", "state.bin"]));
    let (_, tail) = tail.split_once('\n').unwrap();
    assert!(!tail.is_empty() && serial.ends_with(tail));
    for other in [other, resumed] {
        check_ax_live(&other);
        assert_eq!(hash, field(&other, "trajectory_hash="));
    }
}

#[test]
fn ax_static_qr_rejects_mixed_unsupported_laws() {
    let dir = fixture::build_dir();
    for law in [
        "Rb out 0 R='if(v(ctl)>2,1k,2k)'",
        "Cb out 0 Q='1f*x*(v(ctl)>2 ? 1 : 2)'",
        "Rb out 0 R='pwl(v(ctl),0,1k,1,2k)'",
        "Rb out 0 R='1k+(1+v(ctl))^v(out)'",
        "Bb out 0 I='1f*ddt(v(ctl))'",
        "Eb b 0 TD=50p VALUE={v(ctl)}",
        "Rb out 0 R='1k+time*1e9'",
        "Lb out 0 flux='1u*(x+x^3)'",
        "Lb out 0 L='1u*(1+v(ctl))'",
        "Bb b 0 V='v(ctl)^2'",
        "Bb out 0 I='1u*v(ctl)'",
        "Rb out 0 R='1k+i(Vx)'",
        "Cb out 0 Q='1f*(x+i(Vx))'",
        "Cb out 0 Q='1f*v(in)'", // prescribed voltage derivative
        "Db out 0 junction\n.model junction D(is=1e-14 rs=2)",
    ] {
        let src = controlled_load(&format!("Rg out 0 R='1k+v(ctl)'\n{law}"));
        fs::write(dir.join("dut.sp"), src).unwrap();
        let (_, log) = success(run(&dir, "ax", 1, &[]));
        assert_eq!(
            field(&log, "reduced_newton_active="),
            "false",
            "{law}: {log}"
        );
    }
}

#[test]
fn ax_static_qr_preset_isolation_matches_87aae2e1() {
    let dir = fixture::build_dir();
    let deck = controlled_load("Cg out 0 Q='100f*(x+v(ctl)*v(ctl))'\nRg out 0 R='1k+200*v(ctl)'");
    // Reproduce the original VX golden at its historical effective 12 ps.
    // Also pin the same circuit at the declared 2 ps below.
    fs::write(dir.join("dut.sp"), deck.replace("0 2p", "0 12p")).unwrap();
    let (_, legacy) = success(run(&dir, "vx", 1, &[]));
    assert_eq!(field(&legacy, "reduced_newton_active="), "false");
    assert_eq!(field(&legacy, "trajectory_hash="), "d110023d4a9ca89a");
    fs::write(dir.join("dut.sp"), deck).unwrap();
    // Hash all accepted states, including the unobserved passive voltage.
    for (preset, options, hash) in [
        ("cx", &[][..], "4028ed29d042981a"),
        ("cx", &["--reduced-newton", "on"], "4028ed29d042981a"),
        ("mx", &[], "d110023d4a9ca89a"),
        ("vx", &[], "694a6e266f90406a"),
        ("ax", &["--reduced-newton", "on"], "3fcfb1ba2184f609"),
        ("ax", &["--reduced-newton", "off"], "b582ba93ada9dbf1"),
        ("ax", &["--tral", "on"], "b582ba93ada9dbf1"),
    ] {
        let (_, log) = success(run(&dir, preset, 1, options));
        let active = preset == "ax" && options == ["--reduced-newton", "on"];
        assert_eq!(
            field(&log, "reduced_newton_active="),
            active.to_string(),
            "{log}"
        );
        assert_eq!(
            field(&log, "trajectory_hash="),
            hash,
            "{preset} {options:?}"
        );
    }
    // AX now retains its step policy independently of reduced Newton.
    // Pin both the AX and unpruned CX sensitivities on their own grids.
    for (preset, expected) in [
        ("ax", "-0.000016568104129294107"),
        ("cx", "-0.000016568104140846687"),
    ] {
        let (sens, _) = success(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&dir)
                .args([
                    "sens",
                    "--netlist",
                    "dut.sp",
                    "--preset",
                    preset,
                    "--analysis",
                    "tran",
                    "--probe",
                    "v(out)",
                ])
                .output()
                .unwrap(),
        );
        assert!(
            sens.contains(&format!("\"rdrive\",300,{expected}\n")),
            "{sens}"
        );
    }
    let diode = controlled_load("Dclamp out 0 junction\n.model junction D(is=1e-14 n=1)");
    fs::write(dir.join("dut.sp"), diode).unwrap();
    let (_, log) = success(run(&dir, "ax", 1, &[]));
    assert_eq!(field(&log, "chord_solves="), "303");
    // The diode uses the host exp and expm1. Keep the original digest on
    // its reference platform and compare every accepted state locally
    // against the legacy path (TRAL disables static Q/R admission).
    let hash = field(&log, "trajectory_hash=");
    assert_ne!(hash, "unavailable");
    #[cfg(all(target_os = "linux", target_arch = "x86_64", target_env = "gnu"))]
    assert_eq!(hash, "5bea531865eedeaa");
    let (_, legacy) = success(run(&dir, "ax", 4, &["--tral", "on"]));
    assert_eq!(hash, field(&legacy, "trajectory_hash="));
}

#[test]
fn ax_static_qr_fold_uses_live_tangents_with_osdi() {
    let dir = fixture::build_dir();
    fixture::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_resistor.c"),
        &dir.join("bank.osdi"),
        &[],
    );
    let mut deck = String::from(
        "Fold at unit voltage
.model load resistor resistance=1k
Iz 0 z 0.3333333333333333
Rz z 0 R='1+v(z)+v(z)^2'
.ic v(z)=0.985
Vin in 0 PWL(0 0 1n 0.1)
.tran 20p 1n 0 5p
.meas tran zstart find v(z) at=0
.save v(z) v(p0)
",
    );
    for i in 0..16 {
        writeln!(
            deck,
            "Ra{i} in x{i} 1k\nCa{i} x{i} 0 1p\nRb{i} x{i} p{i} 1k\nN{i} p{i} 0 load"
        )
        .unwrap();
    }
    deck.push_str(".end\n");
    fs::write(dir.join("dut.sp"), deck).unwrap();
    let (wave, log) = success(run(&dir, "ax", 1, &["--osdi", "bank.osdi"]));
    check_ax_live(&log);
    assert_eq!(field(&log, "interior_dim="), "16", "{log}");
    let rows = samples(&wave);
    assert_eq!(
        log.lines()
            .find_map(|s| s.strip_prefix("zstart = "))
            .unwrap()
            .parse::<f64>()
            .unwrap(),
        0.985
    );
    assert!((rows.last().unwrap()[1] - 1.).abs() < 1e-6);
    let (reference, _) = success(run(
        &dir,
        "ax",
        1,
        &["--osdi", "bank.osdi", "--reduced-newton", "off"],
    ));
    compare_wave(&wave, &reference, 2e-6);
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
    assert_eq!(field(&log, "trajectory_hash="), "c6e2c266f92ac3f2");
    assert_eq!(a, success(run(&dir, "ax", 1, &[])).0);
    // Without an explicit TMAX, VX and MX share both the scaled step
    // ceiling and the edge-resolution reference.
    fs::write(dir.join("dut.sp"), CAPACITORS.replace(" 0 50p", "")).unwrap();
    assert_eq!(
        success(run(&dir, "vx", 1, &[])).0,
        success(run(&dir, "mx", 1, &[])).0
    );
    fs::write(dir.join("dut.sp"), CAPACITORS).unwrap();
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
    let (_, log) = success(run(&dir, "vx", 1, &["--reduced-newton", "off"]));
    assert_eq!(field(&log, "reduced_newton_active="), "false");
    assert_eq!(field(&log, "trajectory_hash="), "9ca9be41f0b5a885");
    let retired = run(&dir, "vx", 1, &["--reduced-newton", "auto"]);
    assert_eq!(retired.status.code(), Some(2));
    assert!(
        String::from_utf8_lossy(&retired.stderr).contains("--reduced-newton requires off or on")
    );
    for args in [
        ["--tral", "on"],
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

// Gate and return are separate floating plates. All MOS terminals belong to
// this island. No unrelated transistor can contribute to the wake counters.
// The driver resistor makes the DAC plate a reducible passive row.
fn floating_plates(cells: usize, stop: &str) -> String {
    let mut deck = format!(
        "Floating MOS plates
.model nch bsim4_ecl type=1
Vdac in 0 PWL(0 0 1n 80u 1.5n 1.2 2.5n 1.20008)
.tran 10p {stop} 0 0.5p uic
.save v(dac0) v(top0) v(bot0)
"
    );
    for i in 0..cells {
        writeln!(
            deck,
            "Nsw{i} bot{i} top{i} bot{i} bot{i} nch w=10u l=1u
Rdrv{i} in dac{i} 10k
C0x{i} top{i} dac{i} 8f
C1x{i} top{i} 0 2f
C2x{i} bot{i} 0 6f
R0x{i} top{i} 0 1e24
R1x{i} bot{i} 0 1e24"
        )
        .unwrap();
    }
    deck.push_str(".end\n");
    deck
}

fn activity(log: &str) -> (u64, u64) {
    assert_eq!(field(log, "reduced_newton_active="), "true", "{log}");
    (
        field(log, "dormant_evals=").parse().unwrap(),
        field(log, "wake_events=").parse().unwrap(),
    )
}

fn check_mos_plate(lib: &Path, mock: bool) {
    let dir = fixture::build_dir();
    let simulate = |p, n| success(run(&dir, p, n, &["--osdi", lib.to_str().unwrap()]));
    // Use one MOSFET for time-local evidence. The slow ramps stay within
    // the anchor radius, separated by a large edge and RC settling.
    let prefix = |stop| {
        fs::write(dir.join("dut.sp"), floating_plates(1, stop)).unwrap();
        simulate("vx", 1)
    };
    let (early, early_wakes) = activity(&prefix("1n").1);
    let (edge, wakes) = activity(&prefix("1.7n").1);
    let (wave, log) = prefix("2.5n");
    let (hits, total_wakes) = activity(&log);
    assert!(
        early > 0 && wakes > early_wakes && total_wakes >= wakes && hits > edge,
        "{log}"
    );
    let actual = samples(&wave);
    assert_eq!(actual.len(), 250);
    assert!(actual.last().unwrap()[2] > 0.6 && actual.last().unwrap()[3] > 0.3);
    for row in &actual {
        let (dac, gate, bulk) = (row[1], row[2], row[3]);
        // UIC starts uncharged. Gate charge redistributes between plates
        // and cancels in their sum. Both bleeds lose < 1e-32 C in 2.5 ns.
        let top = 8. * (gate - dac) + 2. * gate;
        let bottom = 6. * bulk;
        assert!(((top + bottom) * 1e-15).abs() < 5e-27, "{row:?}");
        if mock {
            // Also check each plate independently using the fixture's
            // nonlinear gate charge in fC, including during wake-up.
            let v = gate - bulk;
            let qg = v * (4. + v * v);
            assert!(
                (top + qg).abs() < 1e-6 && (bottom - qg).abs() < 1e-6,
                "{row:?}"
            );
        }
    }
    // MX scales TMAX by six. Give it the same 0.5 ps ceiling as VX.
    let matched = floating_plates(1, "2.5n").replace("0.5p uic", "{0.5p/6} uic");
    fs::write(dir.join("dut.sp"), matched).unwrap();
    let mx = simulate("mx", 1).0;
    fs::write(dir.join("dut.sp"), floating_plates(1, "2.5n")).unwrap();
    compare_wave(&wave, &mx, 1e-6);
    compare_wave(&wave, &simulate("cx", 1).0, 5e-5);
    // Retain the original comparison at the former 3 ps effective ceiling too.
    let legacy_mx = simulate("mx", 1).0;
    let legacy = floating_plates(1, "2.5n").replace("0.5p uic", "3p uic");
    fs::write(dir.join("dut.sp"), legacy).unwrap();
    compare_wave(&simulate("vx", 1).0, &legacy_mx, 1e-6);
    // Cross the parallel dispatch threshold and include a partial batch.
    fs::write(dir.join("dut.sp"), floating_plates(129, "2.5n")).unwrap();
    let (serial, log) = simulate("vx", 1);
    let (hits, wakes) = activity(&log);
    assert!(hits > 0 && wakes > 0, "{log}");
    for n in [2, 4, 8] {
        let (other, profile) = simulate("vx", n);
        assert_eq!(activity(&profile), (hits, wakes));
        assert_eq!(
            field(&profile, "trajectory_hash="),
            field(&log, "trajectory_hash=")
        );
        assert_eq!(other, serial);
    }
}

#[test]
fn mock_osdi_floating_gate_conserves_charge_through_sleep_wake_sleep() {
    let dir = fixture::build_dir();
    let lib = dir.join("mos.osdi");
    fixture::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_bsim.c"),
        &lib,
        &[
            "-DMODEL_NAME=\"bsim4_ecl\"",
            "-DREAL_VERSION",
            "-DVX_CHARGE",
        ],
    );
    check_mos_plate(&lib, true);
}

#[test]
fn bsim4_floating_gate_conserves_charge_through_sleep_wake_sleep() {
    let lib = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !lib.is_file() {
        eprintln!("optional native test needs {}", lib.display());
        return;
    }
    check_mos_plate(&lib, false);
}
