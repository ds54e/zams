#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;

use json::Json;
use std::path::Path;
use std::process::Command;

const MANIFEST: &str = "tests/pdk_qual/tier_a_manifest.json";
const CASES: [&str; 18] = [
    "cmos_inverter",
    "ring_oscillator",
    "differential_pair",
    "mirror_ota",
    "diode_reference",
    "charge_pump",
    "switched_cap",
    "rlc_tank",
    "coupled_inductor",
    "adc_comparator",
    "rc_ladder",
    "noise_filter",
    "pll_charge_pump",
    "sar_cdac",
    "ldo_load_step",
    "sample_hold",
    "colpitts_startup",
    "differential_cascode",
];

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .nth(2)
        .unwrap()
}

fn run(args: &[&str]) -> Json {
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(root())
        .args(args)
        .output()
        .unwrap();
    assert!(output.status.success(), "{args:?} {output:?}");
    json::parse(std::str::from_utf8(&output.stdout).unwrap())
}

#[test]
fn tier_a_matches_goldens_and_is_bit_identical_at_one_and_four_threads() {
    let manifest = json::parse(&std::fs::read_to_string(root().join(MANIFEST)).unwrap());
    let report = run(&[
        "check",
        "--manifest",
        MANIFEST,
        "--thread-set",
        "1,4",
        "--json",
    ]);

    assert_eq!(manifest["schema_version"].number(), 2.);
    assert_eq!(report["schema"].string(), "zams.result/3");
    let report = &report["summary"];
    assert!(matches!(report["passed"], Json::True));
    assert_eq!(report["total"].number(), CASES.len() as f64);
    assert_eq!(report["failed"].number(), 0.);
    assert_eq!(report["completed"].number(), 0.);
    let inputs = manifest["cases"].array();
    let results = report["cases"].array();
    assert_eq!(inputs.len(), CASES.len());
    assert_eq!(results.len(), CASES.len());
    for ((input, case), name) in inputs.iter().zip(results).zip(CASES) {
        assert_eq!(input["name"].string(), name);
        let deck = Path::new(input["netlist"].string());
        assert_eq!(deck.file_stem().unwrap(), name);
        assert_eq!(input["golden_csv"].string(), format!("golden/{name}.csv"));
        assert_eq!(case["name"].string(), name);
        assert_eq!(case["status"].string(), "PASS", "{name}");
        let limit = input["max_abs_v"].number();
        let error = case["max_abs_error"].number();
        assert_eq!(limit, 1e-6, "{name}");
        assert_eq!(case["max_error_by_unit"]["V"].number(), error, "{name}");
        assert!((0.0..=limit).contains(&error), "{name}: {error} V");
        assert!(matches!(case["determinism_0_ulp"], Json::True), "{name}");
        let digest = case["csv_sha256"].string();
        assert_eq!(digest.len(), 64, "{name}");
        assert!(digest.bytes().all(|b| b.is_ascii_hexdigit()), "{name}");
        let seconds = case["wall_s"].number();
        assert!(seconds.is_finite() && seconds >= 0., "{name}");
    }
}

// The Tier-A manifest checks transients. Exercise the same filter's frequency
// sweeps against the one-pole transfer function and Johnson noise.
#[test]
fn tier_a_filter_ac_and_noise_match_the_rc_response() {
    let sweep = |analysis| {
        run(&[
            analysis,
            "--netlist",
            "tests/pdk_qual/decks/noise_filter.sp",
            "--probe",
            "v(out)",
            "--json",
        ])
    };
    let ac = sweep("ac");
    let noise = sweep("noise");
    let (ac, noise) = (
        &ac["runs"].array()[0]["table"],
        &noise["runs"].array()[0]["table"],
    );
    assert_eq!(ac["columns"].array()[3]["name"].string(), "magnitude");
    assert_eq!(noise["columns"].array()[1]["name"].string(), "output_psd");
    let gains = ac["rows"].array();
    let spectra = noise["rows"].array();
    assert_eq!(gains.len(), 5);
    assert_eq!(spectra.len(), 5);
    let thermal_psd = 4. * 1.380649e-23 * 300.15 * 1e3;
    for (i, (gain, psd)) in gains.iter().zip(spectra).enumerate() {
        let hz = 1e4 * 10_f64.powf(i as f64 / 2.);
        let gain_squared = 1. / (1. + (std::f64::consts::TAU * hz * 1e-6).powi(2));
        assert!((gain.at(0) / hz - 1.).abs() < 1e-12);
        assert!((psd.at(0) / hz - 1.).abs() < 1e-12);
        assert!(
            (gain.at(3) / gain_squared.sqrt() - 1.).abs() < 1e-9,
            "{hz} Hz"
        );
        assert!(
            (psd.at(1) / (thermal_psd * gain_squared) - 1.).abs() < 1e-9,
            "{hz} Hz"
        );
    }
}
