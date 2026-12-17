#[path = "support/test_dir.rs"]
mod test_dir;

use std::{fs, path::PathBuf, process::Command};

const DECK: &str = "independent source and thermal noise
Vdraw draw 0 1
R1 out 0 1k
.tran 0.25n 8n
.meas tran power rms v(out)
.end
";
const MAX_SEED: &str = "18446744073709551615";

struct Bench(PathBuf);

impl Bench {
    fn new() -> Self {
        Self(test_dir::create("zams-mc-noise"))
    }

    fn run(&self, command: &str, args: &[&str]) -> (String, String) {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args([command, "--netlist", "dut.sp", "--noise-fmax", "500meg"])
            .args(args)
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        (
            String::from_utf8(output.stdout).unwrap(),
            String::from_utf8(output.stderr).unwrap(),
        )
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn source_and_noise_streams_are_independent_across_uneven_batches() {
    let bench = Bench::new();
    fs::write(bench.0.join("dut.sp"), DECK).unwrap();
    let trials = |seed: &str, noise_seed: &str, threads: &str| {
        let (csv, _) = bench.run(
            "mc",
            &[
                "--analysis",
                "tran",
                "--runs",
                "7",
                "--threads",
                threads,
                "--source",
                "Vdraw",
                "--mean",
                "1",
                "--sigma",
                "0.1",
                "--seed",
                seed,
                "--noise-seed",
                noise_seed,
                "--probe",
                "v(draw),v(out)",
            ],
        );
        let mut lines = csv.lines();
        assert_eq!(
            lines.next(),
            Some("run,source_value,status,v(draw),v(out),power")
        );
        let mut draws = Vec::new();
        let mut noise = Vec::new();
        for run in 0..7 {
            let row = lines.next().unwrap();
            let fields: Vec<_> = row.split(',').collect();
            assert_eq!(fields.len(), 6, "{row}");
            assert_eq!(fields[0], run.to_string());
            assert_eq!(fields[2], "ok", "{row}");
            assert_eq!(fields[1], fields[3], "{row}");
            let draw = fields[1].parse::<f64>().unwrap();
            let last = fields[4].parse::<f64>().unwrap();
            let rms = fields[5].parse::<f64>().unwrap();
            assert!(draw.is_finite() && last.is_finite() && rms.is_finite() && rms > 0.);
            draws.push(draw);
            noise.push((last, rms));
        }
        assert_eq!(lines.next(), None);
        (draws, noise)
    };

    let (draws, noise) = trials("17", MAX_SEED, "1");
    let (other_draws, same_noise) = trials("18", MAX_SEED, "3");
    assert_ne!(draws, other_draws);
    assert_eq!(noise, same_noise);
    // Adjacent seeds near u64::MAX would alias if parsed through binary64.
    let (same_draws, other_noise) = trials("17", "18446744073709551614", "3");
    assert_eq!(draws, same_draws);
    assert_ne!(noise, other_noise);
}

#[test]
fn overflowing_noise_seed_preserves_failed_mc_rows_and_diagnostics() {
    let bench = Bench::new();
    fs::write(bench.0.join("dut.sp"), DECK).unwrap();
    let (csv, diagnostics) = bench.run(
        "mc",
        &[
            "--analysis",
            "tran",
            "--runs",
            "3",
            "--threads",
            "2",
            "--probe",
            "v(out)",
            "--noise-seed",
            "18446744073709551616",
        ],
    );
    assert!(
        csv.lines().eq([
            "run,status,v(out),power",
            "0,failed,,",
            "1,failed,,",
            "2,failed,,"
        ]),
        "{csv}"
    );
    for run in 0..3 {
        assert!(
            diagnostics.contains(&format!("MC run {run}: --noise-seed")),
            "{diagnostics}"
        );
    }
}

#[test]
fn crlf_deck_and_native_checkpoint_path_replay_the_lf_trace() {
    let bench = Bench::new();
    let deck = bench.0.join("dut.sp");
    let sim = |args: &[&str]| {
        bench
            .run(
                "sim",
                &[&["--probe", "v(out)", "--noise-seed", MAX_SEED][..], args].concat(),
            )
            .0
    };
    fs::write(&deck, DECK).unwrap();
    let reference = sim(&[]);
    fs::write(&deck, DECK.replace('\n', "\r\n")).unwrap();
    let directory = PathBuf::from("noise states");
    fs::create_dir(bench.0.join(&directory)).unwrap();
    let state = directory.join("試行 1.bin");
    let path = state.to_str().unwrap();
    let cold = sim(&["--save-at", "2.25e-9", "--save-state", path]);
    assert_eq!(cold, reference);
    assert!(bench.0.join(&state).is_file());
    let warm = sim(&["--restore", path]);
    let expected = reference
        .lines()
        .skip(1)
        .filter(|row| row.split_once(',').unwrap().0.parse::<f64>().unwrap() > 2.25e-9);
    assert!(warm.lines().count() > 1);
    assert!(warm.lines().skip(1).eq(expected), "{warm}");
}
