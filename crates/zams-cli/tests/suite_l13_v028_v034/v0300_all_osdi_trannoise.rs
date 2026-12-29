#[path = "../v0300/mod.rs"]
mod v0300;
use v0300::*;
#[allow(dead_code)]
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

fn fixture(mode: &str) -> Bench {
    let b = Bench::new();
    b.write("a.sp","* mixed\n.model dut resistor\nN1 out 0 dut\nR1 out 0 1k\n.trannoise fmax=500meg seed=1 flicker=yes\n.tran 1n 64n\n.end\n");
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    native::compile(&source, &b.0.join("mixed.osdi"), &["-DVERSION_04", mode]);
    b
}
const ARGS: &[&str] = &[
    "sim",
    "--netlist",
    "a.sp",
    "--osdi",
    "mixed.osdi",
    "--probe",
    "v(out)",
];
#[test]
fn runtime_and_load_psd_verdicts() {
    for (mode, code) in [
        ("-DBAD_WHITE_PSD", 3),
        ("-DBAD_COLORED_PSD", 3),
        ("-DRUNTIME_BAD_EDGE", 5),
        ("-DNONPASSIVE_TABLE", 5),
        ("-DZERO_COLORED_PSD", 0),
    ] {
        let b = fixture(mode);
        let s = b.run(&[ARGS, &["--json"]].concat(), code);
        assert_eq!(value(&s, "exit_code"), code as f64);
    }
}
#[test]
fn invalid_runtime_flicker_parameters_are_inconclusive() {
    // The 1 Hz density is valid even when the separate law is unusable.
    for mode in [
        "-DFLICKER_EXPONENT=NAN",
        "-DFLICKER_POWER=NAN",
        "-DFLICKER_EXPONENT=-1.",
        "-DFLICKER_POWER=-1.",
    ] {
        let s = fixture(mode).run(&[ARGS, &["--json"]].concat(), 5);
        assert!(s.contains("INCONCLUSIVE") && s.contains("1/f"), "{s}");
    }
}

#[test]
fn ac_runtime_psd_is_inconclusive_with_or_without_ranking() {
    let b = fixture("-DRUNTIME_BAD_EDGE");
    b.write("ac.sp", "* noise\n.model dut resistor\nN1 out 0 dut\nI1 0 out ac 1\n.noise v(out) I1 lin 2 1meg 500meg\n.end\n");
    let args = [
        "noise",
        "--netlist",
        "ac.sp",
        "--osdi",
        "mixed.osdi",
        "--json",
    ];
    for extra in [&[][..], &["--top-k", "1"]] {
        let s = b.run(&[&args[..], extra].concat(), 5);
        assert!(s.contains("INCONCLUSIVE") && s.contains("PSD"), "{s}");
    }
}

#[test]
fn fitted_sources_keep_state_across_restart() {
    for mode in ["-DPASSIVE_TABLE", "-DNO_PARAMS"] {
        let b = fixture(mode);
        let full = b.run(
            &[ARGS, &["--save-state", "cell", "--save-at", "32n"]].concat(),
            0,
        );
        let resumed = b.run(&[ARGS, &["--restart", "cell"]].concat(), 0);
        assert!(resumed.lines().count() > 10);
        assert!(full.ends_with(resumed.split_once('\n').unwrap().1));
        for n in ["4", "8", "12", "20"] {
            assert_eq!(full, b.run(&[ARGS, &["--threads", n]].concat(), 0));
        }
    }
}
#[test]
fn white_clock_preserves_correlated_drain_gate_thermal_noise() {
    let Some(root) = zams_cli::env_compat::OSDI_DIR.get() else {
        return;
    };
    let lib = std::path::PathBuf::from(root).join("osdi/bsim4_ecl.osdi");
    let b = Bench::new();
    b.write("a.sp", include_str!("../v0300/bsim.sp"));
    let flags = [
        "sim",
        "a.sp",
        "--osdi",
        lib.to_str().unwrap(),
        "--probe",
        "i(vg)",
        "--noise-fmax",
        "100meg",
    ];
    // With KF=0, enabling flicker must leave the entire gate trace
    // unchanged. The TNOIMOD=2 thermal pair still drives the gate.
    let white = b.run(&[&flags[..], &["--threads", "1"]].concat(), 0);
    assert!(white
        .lines()
        .skip(1)
        .any(|line| { line.split_once(',').unwrap().1.parse::<f64>().unwrap() != 0. }));
    for threads in ["1", "4"] {
        let args = [&flags[..], &["--threads", threads]].concat();
        assert_eq!(white, b.run(&args, 0));
        assert_eq!(white, b.run(&[&args[..], &["--noise-flicker"]].concat(), 0));
    }
}

#[test]
fn coherent_gate_has_band_guard() {
    let Some(root) = zams_cli::env_compat::OSDI_DIR.get() else {
        return;
    };
    let lib = std::path::PathBuf::from(root).join("osdi/bsim4_ecl.osdi");
    let b = Bench::new();
    b.write("a.sp", include_str!("../v0300/bsim.sp"));
    let args = [
        "sim",
        "--netlist",
        "a.sp",
        "--osdi",
        lib.to_str().unwrap(),
        "--probe",
        "i(vg)",
        "--noise-fmax",
    ];
    let s = b.run(&[&args[..], &["100g", "--json"]].concat(), 5);
    assert!(s.contains("TNOIMOD=2"));
    let unresolved = b.run(
        &[
            "noise",
            "--netlist",
            "a.sp",
            "--osdi",
            lib.to_str().unwrap(),
            "--sample-phase",
            "10n",
            "--probe",
            "v(d)",
            "--json",
        ],
        5,
    );
    assert!(unresolved.contains("TNOIMOD=2"));
    let serial = b.run(&[&args[..], &["100meg"]].concat(), 0);
    for n in ["4", "8", "12", "20"] {
        assert_eq!(
            serial,
            b.run(&[&args[..], &["100meg", "--threads", n]].concat(), 0)
        );
    }
}
