//! Analytical CLI oracles. The `teeth` filter also runs both ±5% deck mutations.
#![forbid(unsafe_code)]
#[path = "../support/cold_cli.rs"]
mod cold_cli;
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;

use cold_cli::Bench;
use std::fs;

const K: f64 = 1.380649e-23;
const Q: f64 = 1.602176634e-19;
const T: f64 = 300.15; // 27 degrees Celsius
const FACTORS: [f64; 3] = [1., 0.95, 1.05];

fn value(b: &Bench, args: &[&str], column: &str) -> f64 {
    let report = json::parse(&b.ok(&[args, &["--format", "json"]].concat()));
    let table = if matches!(args[0], "op" | "dc") {
        &report["runs"].array()[0]["table"]
    } else {
        &report
    };
    let index = table["columns"]
        .array()
        .iter()
        .position(|c| match c {
            json::Json::String(s) => s == column,
            _ => c["name"].string() == column,
        })
        .unwrap_or_else(|| panic!("missing {column} in {report:?}"));
    let rows = table["rows"].array();
    assert_eq!(rows.len(), 1, "{report:?}");
    let result = rows[0].at(index);
    assert!(result.is_finite(), "{report:?}");
    result
}

// Mutations must still solve to the perturbed analytical value. A failed
// simulation, NaN or unrelated wrong result cannot count as detection.
fn check(actual: f64, nominal: f64, expected: f64, tolerance: f64) {
    let agrees = |reference: f64| (actual / reference - 1.).abs() <= tolerance;
    assert!(
        agrees(expected),
        "measured {actual:e}, expected {expected:e}"
    );
    assert_eq!(
        agrees(nominal),
        nominal == expected,
        "measured {actual:e}, nominal {nominal:e}"
    );
}

#[test]
fn teeth_local_johnson_noise_in_linear_and_shooting_analyses() {
    let b = Bench::new();
    let johnson = |r| 4. * K * (T + 300.) * r;
    for factor in FACTORS {
        let r = 1000. * factor;
        b.deck(&format!(".temp 27\nI1 0 out SIN(0 1m 1meg) AC 1\nR1 out 0 {r} dtemp=300\n.tran 1n 1u\n.noise v(out) I1 lin 1 100k 100k"));
        for args in [
            &["noise", "case.sp"][..],
            &[
                "pnoise",
                "case.sp",
                "--period",
                "1u",
                "--frequency",
                "100k",
                "--probe",
                "v(out)",
            ],
        ] {
            check(
                value(&b, args, "output_psd"),
                johnson(1000.),
                johnson(r),
                1e-10,
            );
        }
    }
}

#[test]
fn teeth_bjt_substrate_and_default_gmin() {
    let b = Bench::new();
    // Collector KCL includes reverse leakage IS + IS/BR (default BR=1).
    // Each grounded junction adds gmin. A collector tie removes one shunt.
    for (substrate, junctions) in [("0", 2.), ("c", 1.)] {
        let collector = |r| (2. - 2e-16 * r) / (1. + junctions * 1e-12 * r);
        for options in ["", ".options gmin=1e-12"] {
            for factor in FACTORS {
                let r = 1e12 * factor;
                b.deck(&format!("{options}\nV1 a 0 2\nR1 a c {r}\nQ1 c 0 0 {substrate} qm\n.model qm npn(is=1e-16)\n.save v(c)\n.op"));
                check(
                    value(&b, &["op", "case.sp"], "v(c)"),
                    collector(1e12),
                    collector(r),
                    1e-10,
                );
            }
        }
    }
}

#[test]
fn teeth_forward_diode_multiplicity_matches_parallel_devices() {
    let b = Bench::new();
    let current = |isat| 2. * isat * (2.2 / (K * T / Q)).exp_m1();
    for factor in FACTORS {
        let isat = 1e-35 * factor;
        let [scaled, parallel] = ["D1 a 0 dm m=2", "D1 a 0 dm m=1\nD2 a 0 dm m=1"].map(|devices| {
            b.deck(&format!(".temp 27\n.options gmin=0 reltol=1e-11 vntol=1e-13\nV1 a 0 2.2\n.model dm d(is={isat:e})\n{devices}\n.save i(v1)\n.op"));
            let amps = -value(&b, &["op", "case.sp"], "i(v1)");
            check(amps, current(1e-35), current(isat), 2e-12);
            amps
        });
        assert!(
            scaled.to_bits().abs_diff(parallel.to_bits()) <= 1,
            "{scaled} vs {parallel}"
        );
    }
}

#[test]
fn extreme_transconductance_keeps_finite_nonzero_noise() {
    let b = Bench::new();
    b.deck(".temp 27\nVin a 0 ac 1\nG1 0 out a 0 1e200\nR1 out 0 1e-200\n.noise v(out) Vin lin 1 100k 100k");
    // gm * R = 1, so input- and output-referred voltage PSDs coincide.
    let expected = 4. * K * T * 1e-200;
    for column in ["output_psd", "input_psd"] {
        let psd = value(&b, &["noise", "case.sp"], column);
        assert!(
            psd > 0. && (psd / expected - 1.).abs() < 1e-13,
            "{column} = {psd:e}"
        );
    }
}

#[test]
fn duplicate_extracted_net_blocks_fail_after_alias_resolution() {
    let b = Bench::new();
    for (file, first, second) in [
        (
            "nets.spef",
            "*R_UNIT 1 OHM\n*D_NET out 0\n*RES\n1 out n 1\n*END",
            "*D_NET out 0\n*RES\n2 out m 2\n*END",
        ),
        (
            "nets.spef",
            "*R_UNIT 1 OHM\n*NAME_MAP\n*1 OUT\n*D_NET *1 0\n*RES\n1 out n 1\n*END",
            "*D_NET out 0\n*RES\n2 out m 2\n*END",
        ),
        (
            "nets.dspf",
            "*|NET OUT 0\nR1 out n 1",
            "*|NET out 0\nR2 out m 2",
        ),
    ] {
        let path = b.0.join(file);
        let args = ["rc", "--netlist", file];
        fs::write(&path, first).unwrap();
        assert!(b.ok(&args).contains("resistors=1"));
        fs::write(path, format!("{first}\n{second}")).unwrap();
        let err = b.error(&args);
        assert!(
            err.contains("duplicate") && err.to_ascii_lowercase().contains("out"),
            "{err}"
        );
    }
}

#[test]
fn unknown_step_parameter_fails_before_output() {
    let b = Bench::new();
    b.deck(".param rv=1k\n.step param typo list 1k 2k\nI1 0 out 1m\nR1 out 0 {rv}\n.op");
    let err = b.error(&["-b", "case.sp"]);
    assert!(err.contains("typo") && err.contains(".step"), "{err}");
    assert!(!b.0.join("case.raw").exists());
}

#[test]
fn sweep_coordinates_match_single_header_csv_and_ohms_law() {
    let b = Bench::new();
    b.deck(".param rv=1k\n.step param rv list 1k 2k\nI1 0 out 1m\nR1 out 0 {rv}\n.op");
    let report = json::parse(&b.ok(&["-b", "case.sp", "--json", "-o", "sweep.csv"]));
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 2);
    let csv = b.text("sweep.csv");
    let mut rows = csv.lines();
    assert_eq!(rows.next(), Some("rv,v(out)"));
    for (run, r) in runs.iter().zip([1000., 2000.]) {
        assert_eq!(run["analysis"].string(), "op");
        assert_eq!(run["coordinates"]["rv"].number(), r);
        let row = rows.next().unwrap();
        assert_eq!(row, format!("{r},{}", 1e-3 * r));
    }
    assert_eq!(rows.next(), None);
}
