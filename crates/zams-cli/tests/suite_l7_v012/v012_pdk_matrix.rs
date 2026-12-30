//! Regenerate with scripts/pdk_diff.py. Verification needs neither ngspice nor Python.
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;

use json::Json;
use std::{
    collections::BTreeSet,
    env, fs,
    path::{Path, PathBuf},
    process::Command,
};
use zams_osdi::OsdiLibrary;

#[cfg(unix)]
use std::os::unix::fs::symlink as symlink_dir;
#[cfg(windows)]
use std::os::windows::fs::symlink_dir;

const PDKS: [&str; 3] = ["SKY130", "GF180MCU", "SG13G2"];
const BENCHES: [&str; 10] = [
    "nmos",
    "pmos",
    "nmos_long",
    "pmos_long",
    "nmos_body",
    "pmos_body",
    "inverter_dc",
    "mirror",
    "nmos_ac",
    "inverter_tran",
];

// A new reference requires reviewing both the data and the pin here.
const GOLDEN_SHA256: &str = "3a19b24ca98449bae7460c2f6304fa383bf79914776eac4291b933da4cce6fff";

fn matrix() -> Json {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/v012_pdk_matrix");
    let path = dir.join("goldens.json");
    assert_eq!(
        fs::read_to_string(dir.join("SHA256SUMS")).unwrap(),
        format!("{GOLDEN_SHA256}  goldens.json\n")
    );
    assert_eq!(OsdiLibrary::file_sha256(&path).unwrap(), GOLDEN_SHA256);
    assert!(fs::metadata(&path).unwrap().len() < 500_000);
    json::parse(&fs::read_to_string(path).unwrap())
}

fn supply(pdk: &str) -> f64 {
    match pdk {
        "SKY130" => 1.8,
        "GF180MCU" => 3.3,
        "SG13G2" => 1.2,
        _ => panic!("unknown PDK {pdk}"),
    }
}

#[test]
fn offline_golden_integrity() {
    let data = matrix();
    assert_eq!(data["ngspice"].string(), "/usr/local/bin/ngspice");
    assert!(data["version_lines"].array()[1]
        .string()
        .starts_with("** ngspice-47 "));
    let mut expected = BTreeSet::new();
    for pdk in PDKS {
        for bench in BENCHES {
            for corner in ["tt", "ss", "ff", "sf", "fs"] {
                for temp in [-40, 27, 125] {
                    expected.insert(format!("{pdk}/{bench}/{corner}/{temp}"));
                }
            }
        }
    }
    assert_eq!(data["cases"].array().len(), 450);
    for case in data["cases"].array() {
        let deck: Vec<_> = case["deck"].array().iter().map(Json::string).collect();
        let name = deck[0];
        assert!(expected.remove(name), "unexpected or repeated case {name}");
        let [pdk, bench, corner, temp] = name.split('/').collect::<Vec<_>>().try_into().unwrap();
        let vdd = supply(pdk);
        assert!(deck.contains(&format!(".temp {temp}").as_str()), "{name}");
        let model = match pdk {
            "SKY130" => format!("__{corner}.corner.spice"),
            "GF180MCU" if corner == "tt" => ".ngspice typical".into(),
            "GF180MCU" => format!(".ngspice {corner}"),
            _ => format!("cornerMOSlv.lib mos_{corner}"),
        };
        assert!(deck.iter().any(|line| line.ends_with(&model)), "{name}");

        let points = case["points"].array();
        let (analysis, count, width) = match bench {
            "inverter_dc" => (".dc Vg ", 101, 2),
            "mirror" => (".dc Vd ", 2, 2),
            "nmos_ac" => (".ac ", 3, 5),
            "inverter_tran" => (".tran ", 1, 8),
            _ => (".dc Vd ", 2, 4),
        };
        assert!(deck.last().unwrap().starts_with(analysis), "{name}");
        assert_eq!(points.len(), count, "{name}");
        for point in points {
            assert_eq!(point.array().len(), width, "{name}");
            assert!(
                point.array().iter().all(|v| v.number().is_finite()),
                "{name}"
            );
        }
        match bench {
            "inverter_dc" => {
                for (i, point) in points.iter().enumerate() {
                    assert!(
                        (point.at(0) - vdd * i as f64 / 100.).abs() < 1e-12,
                        "{name}"
                    );
                }
                assert!(
                    points[0].at(1) > 0.9 * vdd && points[100].at(1) < 0.1 * vdd,
                    "{name}"
                );
            }
            "mirror" => {
                assert!(deck.contains(&"Iref 0 g 50u"), "{name}");
                assert!(
                    points[1].at(1) > points[0].at(1) && points[0].at(1) > 0.,
                    "{name}"
                );
            }
            "nmos_ac" => {
                for (point, hz) in points.iter().zip([1e6, 500.5e6, 1e9]) {
                    assert_eq!(point.at(0), hz, "{name}");
                    assert!(point.at(1) > 0. && point.at(3) > 0., "{name}");
                }
            }
            "inverter_tran" => {
                let p = &points[0];
                assert!(
                    p.at(0) > 0. && p.at(1) > 0. && p.at(5) > 0.9 * vdd,
                    "{name}"
                );
            }
            _ => {
                let sign = if bench.starts_with('n') { 1. } else { -1. };
                assert_eq!(points[0].at(0), sign * 0.05, "{name}");
                assert!((points[1].at(0) - sign * vdd).abs() < 1e-14, "{name}");
                assert!(
                    points
                        .iter()
                        .all(|p| p.array().iter().all(|v| v.number() != 0.)),
                    "{name}"
                );
                assert_eq!(
                    deck.iter().any(|s| s.contains(" l=1.2u")),
                    bench.ends_with("_long"),
                    "{name}"
                );
                if bench.ends_with("_body") {
                    assert!(deck.iter().any(|s| s.contains(" d g 0 b ")), "{name}");
                    assert!(
                        deck.contains(&format!("Vb b 0 {}", -sign * 0.3).as_str()),
                        "{name}"
                    );
                }
            }
        }
    }
    assert!(expected.is_empty(), "missing cases {expected:?}");
}

struct Bench(PathBuf);

impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn installed(data: &Json) -> Option<Bench> {
    let required = env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() == Ok("1");
    let home = if cfg!(windows) { "USERPROFILE" } else { "HOME" };
    let Some(tier3) = env::var_os("ZAMS_TIER3_DIR")
        .map(PathBuf::from)
        .or_else(|| env::var_os(home).map(|p| PathBuf::from(p).join("zams-tier3")))
    else {
        assert!(
            !required,
            "ZAMS_REQUIRE_PDK_BUNDLES=1 missing bundle input directory, set ZAMS_TIER3_DIR"
        );
        eprintln!("Skipping live PDK matrix, neither ZAMS_TIER3_DIR nor {home} is set");
        return None;
    };
    let bundle = zams_cli::env_compat::OSDI_DIR
        .absolute_path()
        .unwrap()
        .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/osdi"));
    let Json::Object(inputs) = &data["sha256"] else {
        panic!("missing input hashes")
    };
    let mut files = Vec::new();
    for (name, digest) in inputs {
        let root = if name.starts_with("osdi/") {
            &bundle
        } else {
            &tier3
        };
        let file = root.join(name);
        if !file.try_exists().unwrap() {
            assert!(
                !required,
                "ZAMS_REQUIRE_PDK_BUNDLES=1 missing bundle input {}",
                file.display()
            );
            eprintln!("Skipping live PDK matrix, missing {}", file.display());
            return None;
        }
        files.push((file, digest.string()));
    }
    for (file, digest) in files {
        assert_eq!(
            OsdiLibrary::file_sha256(&file).unwrap(),
            digest,
            "{}",
            file.display()
        );
    }
    let dir =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("v012-pdk-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let bench = Bench(dir);
    symlink_dir(
        zams_api::clean_canonicalize(&tier3.join("pdks")).unwrap(),
        bench.0.join("pdks"),
    )
    .unwrap();
    symlink_dir(
        zams_api::clean_canonicalize(&bundle.join("osdi")).unwrap(),
        bench.0.join("osdi"),
    )
    .unwrap();
    Some(bench)
}

#[test]
fn required_missing_bundle_fails() {
    // Exercise the real test's early return without mutating the parent environment.
    let missing = Path::new(env!("CARGO_TARGET_TMPDIR")).join("v012-missing-bundle");
    for variable in ["ZAMS_OSDI_DIR", "ZAMS_TIER3_DIR"] {
        let out = Command::new(env::current_exe().unwrap())
            .args(["--exact", "v012_pdk_matrix::real_pdk_matrix", "--nocapture"])
            .env("ZAMS_REQUIRE_PDK_BUNDLES", "1")
            .env(variable, &missing)
            .output()
            .unwrap();
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success()
                && error.contains("ZAMS_REQUIRE_PDK_BUNDLES=1 missing bundle input"),
            "missing {variable} did not trigger the expected panic: {out:?}"
        );
    }
}

fn simulate(dir: &Path, pdk: &str, bench: &str, name: &str, threads: &str) -> String {
    let lib = if pdk == "SG13G2" {
        "osdi/psp103.osdi"
    } else {
        "osdi/bsim4_ecl.osdi"
    };
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    match bench {
        "inverter_dc" => cmd.args(["dc", "--probe", "v(d)"]),
        "mirror" => cmd.args(["dc", "--probe", "i(vd)"]),
        // The AC CLI enables multiple simultaneous probes with a raw destination.
        "nmos_ac" => cmd.args([
            "ac",
            "--probe",
            "i(vg),i(vd)",
            "--raw-out",
            &format!("{pdk}.raw"),
        ]),
        "inverter_tran" => cmd.args(["tran", "--probe", "v(g),v(d)"]),
        _ => cmd.arg("dc"),
    };
    let out = cmd
        .current_dir(dir)
        .args([
            "--netlist",
            &format!("{pdk}.sp"),
            "--osdi",
            lib,
            "--threads",
            threads,
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{name} {threads}T: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn columns<const N: usize>(name: &str, csv: &str, keys: [&str; N]) -> Vec<[f64; N]> {
    let mut rows = csv.lines();
    let header = rows.next().unwrap();
    let indices = keys.map(|key| {
        header
            .split(',')
            .position(|s| s == key)
            .unwrap_or_else(|| panic!("{name}: missing {key}"))
    });
    rows.map(|row| {
        let fields: Vec<_> = row.split(',').collect();
        indices.map(|i| {
            let value = fields[i].parse::<f64>().unwrap();
            assert!(value.is_finite(), "{name}: {row}");
            value
        })
    })
    .collect()
}

#[test]
fn real_pdk_matrix() {
    let data = matrix();
    let Some(bench) = installed(&data) else {
        return;
    };
    // Each PDK owns its netlist and raw file. Bound simultaneous CLI jobs to three.
    let reports = std::thread::scope(|scope| {
        let workers = PDKS.map(|pdk| scope.spawn(|| run_pdk(&bench.0, &data, pdk)));
        workers.map(|worker| worker.join().unwrap())
    });
    let mut failures = Vec::new();
    let mut passed = 0;
    println!("\nPDK         PASS  1T=4T   DC (%)   V (mV)   AC (dB)  AC (deg)  derived (%)");
    for (pdk, report) in PDKS.into_iter().zip(reports) {
        println!(
            "{pdk:<10} {:>5} {:>6}  {:>8.2e} {:>8.2e} {:>9.2e} {:>9.2e} {:>12.2e}",
            report.passed,
            report.replayed,
            report.dc_rel * 100.,
            report.volts * 1e3,
            report.db,
            report.degrees,
            report.derived_rel * 100.
        );
        passed += report.passed;
        failures.extend(report.failures);
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    assert_eq!(passed, 450);
    println!("{passed}/450 passed with 0 ULP difference between 1T and 4T");
}

fn run_pdk(dir: &Path, data: &Json, pdk: &str) -> Report {
    let mut report = Report::default();
    for case in data["cases"].array() {
        let deck: Vec<_> = case["deck"].array().iter().map(Json::string).collect();
        let name = deck[0];
        if !name.starts_with(pdk) {
            continue;
        }
        let bench = name.split('/').nth(1).unwrap();
        fs::write(
            dir.join(format!("{pdk}.sp")),
            format!("{}\n.end\n", deck.join("\n")),
        )
        .unwrap();
        let csv = simulate(dir, pdk, bench, name, "1");
        let parallel = simulate(dir, pdk, bench, name, "4");
        // Round-trip CSV preserves every f64 bit, including signed zero. Check
        // every waveform sample before reducing it to compact measurements.
        assert!(csv == parallel, "{name}: 1T vs 4T differs (expected 0 ULP)");
        report.replayed += 1;
        report.compare(
            name,
            bench,
            &csv,
            case["points"].array(),
            supply(pdk),
            &data["columns"],
        );
    }
    assert_eq!(report.replayed, 150, "{pdk}");
    report
}

// Switching voltage at Vin = Vout, and peak absolute secant gain on the same grid.
fn transfer(curve: &[[f64; 2]]) -> (f64, f64) {
    let mut vm = None;
    let mut gain = 0.0_f64;
    for pair in curve.windows(2) {
        let [x, y] = pair[0];
        let [u, v] = pair[1];
        assert!(u > x);
        gain = gain.max((y - v) / (u - x));
        if y >= x && v < u {
            vm = Some(x + (u - x) * (y - x) / (u - x + y - v));
        }
    }
    (vm.expect("missing inverter crossing"), gain)
}

fn transient(name: &str, csv: &str, vdd: f64) -> [f64; 8] {
    let rows = columns(name, csv, ["time_s", "v(g)", "v(d)"]);
    assert_eq!(rows.len(), 1700, "{name}");
    for (i, row) in rows.iter().enumerate() {
        assert!(
            (row[0] - (i + 1) as f64 * 2e-12).abs() < 1e-20,
            "{name} time grid"
        );
    }
    let crossing = |col: usize, rising: bool| {
        let level = vdd / 2.;
        for pair in rows.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            if (rising && a[col] < level && b[col] >= level)
                || (!rising && a[col] >= level && b[col] < level)
            {
                return a[0] + (b[0] - a[0]) * (level - a[col]) / (b[col] - a[col]);
            }
        }
        panic!("{name}: missing 50% crossing")
    };
    // The 2 ps print grid starts at the first interval, excluding t=0.
    let sample = |ps: usize| rows[ps / 2 - 1][2];
    [
        crossing(2, false) - crossing(1, true),
        crossing(2, true) - crossing(1, false),
        sample(100),
        sample(1600),
        sample(3400),
        sample(100) - sample(1600),
        sample(200),
        sample(1800),
    ]
}

#[derive(Default)]
struct Report {
    passed: usize,
    replayed: usize,
    dc_rel: f64,
    volts: f64,
    db: f64,
    degrees: f64,
    derived_rel: f64,
    failures: Vec<String>,
}

impl Report {
    fn check(&mut self, name: &str, label: &str, actual: f64, expected: f64, limit: f64) -> f64 {
        let error = (actual - expected).abs();
        if !error.is_finite() || error > limit {
            self.failures.push(format!(
                "{name} {label}: got {actual}, expected {expected}, abs error {error} > {limit}"
            ));
        }
        error
    }

    fn voltage(&mut self, name: &str, label: &str, actual: f64, expected: f64) {
        let error = self.check(name, label, actual, expected, 2e-3);
        self.volts = self.volts.max(error);
    }

    fn dc(&mut self, name: &str, label: &str, actual: f64, expected: f64) {
        let error = self.check(
            name,
            label,
            actual,
            expected,
            (0.01 * expected.abs()).max(1e-9),
        );
        self.dc_rel = self.dc_rel.max(error / expected.abs());
    }

    // Gain, current ratios, output resistance and propagation delays.
    fn derived(&mut self, name: &str, label: &str, actual: f64, expected: f64) {
        assert!(expected.is_finite() && expected > 0., "{name} {label}");
        let error = self.check(name, label, actual, expected, 0.01 * expected);
        self.derived_rel = self.derived_rel.max(error / expected);
    }

    fn compare(
        &mut self,
        name: &str,
        bench: &str,
        csv: &str,
        points: &[Json],
        vdd: f64,
        labels: &Json,
    ) {
        let before = self.failures.len();
        match bench {
            "inverter_dc" => {
                let curve = columns(name, csv, ["source_value", "v(d)"]);
                assert_eq!(curve.len(), points.len(), "{name}");
                let reference: Vec<_> = points.iter().map(|p| [p.at(0), p.at(1)]).collect();
                for ([vin, out], [x, y]) in curve.iter().zip(&reference) {
                    assert!((vin - x).abs() < 1e-12, "{name} Vin");
                    self.voltage(name, &format!("Vout at {vin} V"), *out, *y);
                }
                let (vm, gain) = transfer(&curve);
                let (vm_ref, gain_ref) = transfer(&reference);
                self.voltage(name, "Vm", vm, vm_ref);
                self.derived(name, "gain", gain, gain_ref);
            }
            "mirror" => {
                let rows = columns(name, csv, ["source_value", "i(vd)"]);
                assert_eq!(rows.len(), 2, "{name}");
                for ([v, i], point) in rows.iter().zip(points) {
                    assert!((v - point.at(0)).abs() < 1e-14, "{name} Vout");
                    self.dc(name, "Iout", -i, point.at(1));
                    self.derived(name, "Iout/Iref", -i / 50e-6, point.at(1) / 50e-6);
                }
                // Large-signal Rout between half supply and full supply.
                let rout = (rows[1][0] - rows[0][0]) / (rows[0][1] - rows[1][1]);
                let expected =
                    (points[1].at(0) - points[0].at(0)) / (points[1].at(1) - points[0].at(1));
                self.derived(name, "Rout", rout, expected);
            }
            "nmos_ac" => {
                let rows = columns(
                    name,
                    csv,
                    [
                        "frequency_hz",
                        "magnitude(i(vg))",
                        "phase_deg(i(vg))",
                        "magnitude(i(vd))",
                        "phase_deg(i(vd))",
                    ],
                );
                assert_eq!(rows.len(), points.len(), "{name}");
                for ([hz, ig, pg, id, pd], point) in rows.into_iter().zip(points) {
                    assert_eq!(hz, point.at(0), "{name}");
                    // Cgg = -I(Vg)/(j*omega), gm = -I(Vd) for a unit gate drive.
                    let cgg = ig / (std::f64::consts::TAU * hz);
                    for (i, mag, phase) in [(1, cgg, pg + 90.), (3, id, pd + 180.)] {
                        let label = labels[bench].array()[i].string();
                        let db = 20. * (mag / point.at(i)).log10();
                        let deg = (phase - point.at(i + 1) + 180.).rem_euclid(360.) - 180.;
                        self.check(name, &format!("{label} at {hz} Hz (dB)"), db, 0., 0.1);
                        self.check(name, &format!("{label} at {hz} Hz (deg)"), deg, 0., 1.);
                        self.db = self.db.max(db.abs());
                        self.degrees = self.degrees.max(deg.abs());
                    }
                }
            }
            "inverter_tran" => {
                for (i, actual) in transient(name, csv, vdd).into_iter().enumerate() {
                    let label = labels[bench].array()[i].string();
                    if i < 2 {
                        self.derived(name, label, actual, points[0].at(i));
                    } else {
                        self.voltage(name, label, actual, points[0].at(i));
                    }
                }
            }
            _ => {
                let rows = columns(name, csv, ["source_value", "id_A", "gm_S", "gds_S"]);
                assert_eq!(rows.len(), points.len(), "{name}");
                for (row, point) in rows.iter().zip(points) {
                    assert!((row[0] - point.at(0)).abs() < 1e-14, "{name} Vds");
                    for (i, &actual) in row.iter().enumerate().skip(1) {
                        let label = labels["mos"].array()[i].string();
                        self.dc(
                            name,
                            &format!("{label} at {} V", row[0]),
                            actual,
                            point.at(i),
                        );
                    }
                }
            }
        }
        self.passed += usize::from(before == self.failures.len());
    }
}
