//! Forced shooting spectra and ngspice control hints through the public CLI.

use crate::{cold_cli::Bench, json};

// The driven junction varies the tangent over the period. Its nonzero KF
// selects the model path both with and without --flicker.
const DIODE: &str = "Vin in 0 sin(0.6 0.1 1meg)
R1 in out 1k
D1 out 0 junction
.model junction d(is=1p kf=1e-14 af=1)
C1 out 0 100p
.tran 15.625n 1u";

fn pnoise<'a>(grid: &'a str, threads: &'a str) -> Vec<&'a str> {
    vec![
        "pss",
        "--pnoise",
        "--netlist",
        "case.sp",
        "--period",
        "1u",
        "--probe",
        "v(out)",
        "--frequency",
        grid,
        "--threads",
        threads,
    ]
}

#[test]
fn forced_model_noise_sweep_is_byte_exact_in_input_order() {
    // The old scalar loop also produces identical bytes at every worker count.
    assert!(include_str!("../../src/periodic.rs").contains(".model_noise_sweep("));
    let b = Bench::new();
    b.deck(DIODE);
    // Leave at least eight offsets after the initial point, including a repeat.
    let grid = "125000,4250000,125000,19500000,1125000,31250,250000,500000,750000,980000";
    for flicker in [true, false] {
        let spectrum = |threads: &str, format: &str| {
            let mut args = pnoise(grid, threads);
            if format == "json" {
                args.push("--json");
            } else {
                args.extend(["--format", format]);
            }
            if flicker {
                args.push("--flicker");
            }
            crate::wave_a::result::serial_provenance(&b.ok(&args))
        };
        let csv = spectrum("1", "csv");
        let report = spectrum("1", "json");
        let table = json::sweep_table(&report);
        let rows = table["rows"].array();
        assert_eq!(rows.len(), grid.split(',').count());
        let mut lines = csv.lines();
        assert_eq!(lines.next(), Some("frequency_hz,output_psd"));
        for (row, hz) in rows.iter().zip(grid.split(',')) {
            assert_eq!(row.at(0), hz.parse::<f64>().unwrap());
            assert!(row.at(1).is_finite() && row.at(1) > 0.);
            let (f, psd) = lines.next().unwrap().split_once(',').unwrap();
            assert_eq!(f.parse::<f64>().unwrap(), row.at(0));
            assert_eq!(psd.parse::<f64>().unwrap().to_bits(), row.at(1).to_bits());
        }
        assert_eq!(lines.next(), None);
        assert_eq!(rows[0].at(1).to_bits(), rows[2].at(1).to_bits());
        for threads in ["4", "8"] {
            assert_eq!(spectrum(threads, "csv"), csv);
            assert_eq!(spectrum(threads, "json"), report);
        }
    }
}

#[test]
fn pnoise_reports_the_first_failing_offset_without_partial_rows() {
    let b = Bench::new();
    b.deck(DIODE);
    // The harmonic requires a full projection before the singular DC band
    // is found. A later negative frequency can fail immediately on another worker.
    for (grid, reason) in [
        ("125k,1meg,-1", "singular 1/f noise frequency"),
        ("125k,-1,1meg", "invalid PNoise frequency"),
    ] {
        let failure = |threads: &str| {
            let mut args = pnoise(grid, threads);
            args.push("--flicker");
            let out = b.run(&args, false);
            assert!(out.stdout.is_empty());
            let log = String::from_utf8(out.stderr).unwrap();
            assert!(log.contains(reason), "{log}");
            (out.status, log)
        };
        let first = failure("1");
        for threads in ["4", "8"] {
            assert_eq!(failure(threads), first);
        }
    }
}

#[test]
fn sim_accepts_num_threads_as_a_hint_and_rejects_other_commands() {
    let b = Bench::new();
    let deck = |setting: &str| {
        b.deck(&format!(
            "V1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n.control\n{setting}\ntran 1n 4n\n.endc"
        ));
    };
    let args = [
        "sim",
        "--netlist",
        "case.sp",
        "--probe",
        "v(out)",
        "--profile",
    ];
    deck("");
    let reference = b.ok(&args);
    assert_eq!(reference.lines().count(), 5);
    for setting in ["set num_threads=8", "SET NUM_THREADS = 8 numdgt=17"] {
        deck(setting);
        for (extra, workers) in [(&[][..], "1"), (&["--threads", "2"], "2")] {
            let run = b.run(&[&args[..], extra].concat(), true);
            assert_eq!(run.stdout, reference.as_bytes());
            let log = String::from_utf8(run.stderr).unwrap();
            assert!(log.contains(&format!("sim threads={workers} ")), "{log}");
        }
    }
    for setting in [
        "set num_threads=8 unknown_var=1",
        "set num_threads_extra=8",
        "set num_threads=0",
        "set num_threads=abc",
        "set num_threads=8\nshell echo unexpected",
    ] {
        deck(setting);
        let run = b.run(&args, false);
        assert_eq!(run.status.code(), Some(3));
        assert!(run.stdout.is_empty());
        let log = String::from_utf8(run.stderr).unwrap();
        assert!(log.contains("unsupported .control command"), "{log}");
    }
}
