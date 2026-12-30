use super::{success, Bench};
use std::{fs, path::Path, process::Command};

fn oracle(bench: &Bench, case: &str) {
    let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/sp/hbsp.py");
    let mut cmd = Command::new(super::PYTHON);
    cmd.current_dir(&bench.0)
        .arg(script)
        .args([env!("CARGO_BIN_EXE_zams"), case]);
    if case == "mixer" {
        let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
        let ng = zams_cli::env_compat::bundled_ngspice(&bundle);
        if ng.is_file() || zams_cli::env_compat::OSDI_DIR.get().is_some() {
            cmd.arg(zams_api::clean_canonicalize(&ng).unwrap());
        }
    }
    eprint!("{}", success(cmd.output().unwrap()));
}

#[test]
fn cold_blocks_and_offset_sweep() {
    oracle(&Bench::new(), "cold");
}

#[test]
fn pumped_all_columns_against_ngspice47() {
    oracle(&Bench::new(), "mixer");
}

#[test]
fn validates_mode_basis_and_output_before_publishing() {
    let bench = Bench::new();
    let deck = "RC\nIdrive a 0 SIN(0 1u 1meg)\nPin a 0 port=1\nR1 a 0 75\nC1 a 0 1n\n.hb 1meg 2";
    fs::write(bench.0.join("keep.s2p"), "existing network").unwrap();
    for (args, expected) in [
        (vec!["--sidebands", "0"], "requires --sp"),
        (vec!["--offsets", "1k"], "requires --sp"),
        (vec!["--touchstone", "keep.s2p"], "requires --sp"),
        (vec!["--sp", "--probe", "v(a)"], "--probe"),
        (vec!["--sp", "--pac"], "exclusively"),
        (vec!["--sp", "--autonomous"], "driven single-tone"),
        (vec!["--sp", "--tones", "1meg,2meg"], "single-tone"),
        (vec!["--sp", "--sidebands", "1,1"], "duplicate"),
        (vec!["--sp", "--sidebands", "0,-3"], "retained range"),
        (vec!["--sp", "--sidebands", "0,"], "signed integers"),
        (
            vec!["--sp", "--offsets", "100k,500k", "--touchstone", "keep.s2p"],
            "offset_hz",
        ),
        (vec!["--sp", "--offsets", "500k"], "offset_hz"),
        (
            vec!["--sp", "--offsets", "2k,1k", "--touchstone", "keep.s2p"],
            "increasing",
        ),
        (
            vec!["--sp", "--touchstone-format", "DB"],
            "requires --touchstone",
        ),
        (
            vec!["--sp", "--sidebands", "0", "--touchstone", "keep.s2p"],
            ".s1p",
        ),
    ] {
        let out = bench.analysis("hb", "dut.sp", deck, &args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && out.stdout.is_empty() && err.contains(expected),
            "{args:?}: {err}"
        );
        assert_eq!(bench.read("keep.s2p"), "existing network");
    }
    for (deck, args, expected) in [
        (
            deck.replace("Pin a 0 port=1", "V1 a 0 0"),
            vec!["--sp"],
            "RF port",
        ),
        (
            format!("{deck}\nPout b 0 port=2 z0=60"),
            vec!["--sp", "--sidebands", "0", "--touchstone", "keep.s2p"],
            "common reference",
        ),
        (
            format!("{deck}\n.temp 20 30"),
            vec!["--sp", "--touchstone", "keep.s2p"],
            "single deck point",
        ),
    ] {
        let out = bench.analysis("hb", "dut.sp", &deck, &args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && out.stdout.is_empty() && err.contains(expected),
            "{err}"
        );
        assert_eq!(bench.read("keep.s2p"), "existing network");
    }
}
