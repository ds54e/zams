//! Run the public examples with only their shipped inputs in the working directory.
use std::f64::consts::TAU;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

#[path = "../../zams-solve/tests/support/json.rs"]
#[allow(dead_code)]
mod json;

struct Example(PathBuf);

impl Example {
    fn new(files: &[&str]) -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let example = loop {
            let id = NEXT.fetch_add(1, Ordering::Relaxed);
            let dir =
                std::env::temp_dir().join(format!("zams-{}-{}-{id}", files[0], std::process::id()));
            match fs::create_dir(&dir) {
                Ok(()) => break Self(dir),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => panic!("cannot create {}: {e}", dir.display()),
            }
        };
        let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
        for file in files {
            fs::copy(source.join(file), example.0.join(file)).unwrap();
        }
        example
    }

    fn run(&self, args: &[&str]) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(args)
            .current_dir(&self.0)
            .env_remove("ZAMS_OSDI_DIR")
            .env_remove("ZAMS_SV_BACKEND")
            .env_remove("ZAMS_SV_BIN")
            .env_remove("XEZIM_BIN")
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    }
}

impl Drop for Example {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn numeric_rows(csv: &str) -> Vec<Vec<f64>> {
    csv.lines()
        .skip(1)
        .map(|line| {
            line.split(',')
                .map(|field| field.parse().unwrap())
                .collect()
        })
        .collect()
}

#[test]
fn rc_floquet_modes_decay() {
    let e = Example::new(&["floquet_rc.sp"]);
    let csv = e.run(&[
        "floquet",
        "--netlist",
        "floquet_rc.sp",
        "--period",
        "1n",
        "--seam",
        "x3,x0",
        "--cells",
        "4",
    ]);
    let rows = numeric_rows(&csv);
    assert_eq!(rows.len(), 16);
    assert!((rows[0][3] - (-1f64).exp()).abs() < 1e-4);
    assert!(rows.iter().all(|r| r[3].hypot(r[4]) < 1. && r[5] < 0.));
}

#[test]
fn hb_resolves_mixer_sidebands() {
    let e = Example::new(&["rf_mixer.sp"]);
    let csv = e.run(&[
        "hb",
        "--netlist",
        "rf_mixer.sp",
        "--probe",
        "v(out)",
        "--pac",
        "100k",
    ]);
    let rows = numeric_rows(&csv);
    assert_eq!(rows.len(), 5);
    for (row, sideband) in rows.iter().zip(-2_i32..=2) {
        assert_eq!(row[1], f64::from(sideband));
        assert_eq!(row[2], 1e5 + 1e6 * f64::from(sideband));
        let expected = if sideband.abs() == 1 { 0.5 } else { 0. };
        assert!((row[5] - expected).abs() < 1e-9);
    }
}

#[test]
fn laplace_filter_matches_its_single_pole() {
    let e = Example::new(&["laplace_filter.sp"]);
    let csv = e.run(&["ac", "--netlist", "laplace_filter.sp", "--probe", "v(out)"]);
    let rows = numeric_rows(&csv);
    assert_eq!(rows.len(), 5);
    for row in rows {
        let wt = TAU * row[0] * 1e-6;
        assert!((row[3] - 1. / wt.hypot(1.)).abs() < 1e-9);
        assert!((row[4] + wt.atan().to_degrees()).abs() < 1e-6);
    }
}

#[test]
fn lossless_pair_couples_into_the_victim_and_recovers_the_data_eye() {
    let e = Example::new(&["mtline_crosstalk.sp"]);
    e.run(&[
        "sim",
        "--netlist",
        "mtline_crosstalk.sp",
        "--probe",
        "v(rx),v(victim)",
        "--wave-out",
        "link.xwf2",
    ]);
    let victim = json::parse(&e.run(&[
        "wave",
        "soa",
        "link.xwf2",
        "--probe",
        "v(victim)",
        "--limit",
        "0.1",
    ]));
    assert!((0.07..0.08).contains(&victim["peak_abs"].number()));
    let eye = json::parse(&e.run(&[
        "wave",
        "eye",
        "link.xwf2",
        "--probe",
        "v(rx)",
        "--ui",
        "1e-9",
        "--cdr",
        "pll",
    ]));
    assert_eq!(eye["cdr"].string(), "pll");
    assert!(eye["locked_transitions"].number() >= 64.);
    assert_eq!(eye["lock_losses"].number(), 0.);
    assert!((eye["ui_hat"].number() / 1e-9 - 1.).abs() < 0.001);
    assert!((0.95e-9..=1.01e-9).contains(&eye["eye_width"].number()));
    assert!((0.49..0.51).contains(&eye["eye_height"].number()));
}

#[test]
fn sar_converts_the_analog_input() {
    let e = Example::new(&["sar_cosim.sp", "sar_cosim.sv", "sar_cosim.json"]);
    let out = e.run(&[
        "cosim",
        "--netlist",
        "sar_cosim.sp",
        "--sv",
        "sar_cosim.sv",
        "--top",
        "sar",
        "--connect",
        "sar_cosim.json",
    ]);
    assert!(out.lines().any(|line| line == "SAR code 101"), "{out}");
}

#[test]
fn simultaneous_copies_of_an_example_are_independent() {
    let first = Example::new(&["floquet_rc.sp"]);
    let second = Example::new(&["floquet_rc.sp"]);
    assert_ne!(first.0, second.0);
    drop(first);
    assert!(second.0.join("floquet_rc.sp").is_file());
}
