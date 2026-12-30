//! Regenerate with scripts/pdk_public_designs.py. Replay only needs the pinned
//! foundry bundles and Zams, with no runtime dependency on Python or ngspice.
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;

use json::Json;
use std::{
    collections::BTreeMap,
    env, fs,
    path::{Path, PathBuf},
    process::Command,
    thread,
};

#[cfg(unix)]
use std::os::unix::fs::symlink as symlink_dir;
#[cfg(windows)]
use std::os::windows::fs::symlink_dir;
use zams_osdi::OsdiLibrary;

const GOLDEN_SHA256: &str = "eacca86f2838ccc9c36eb1969d6899f19b465740258d8520bcf5846f70c264bd";
const NGSPICE_SHA256: &str = "0069c08054d4061a5ab973fa620095b4e059d5c6a3cf6eeaa34a8d2b1e0ae0c8";
const BSIM: &str = "osdi/bsim4_ecl.osdi";
const PSP: &str = "osdi/psp103.osdi";

const DESIGNS: [(&str, &str, &str); 18] = [
    ("SKY130", "widlar", "dc"),
    ("SKY130", "comparator", "dc"),
    ("SKY130", "ota_5t", "ac"),
    ("SKY130", "shunt_feedback", "ac"),
    ("SKY130", "sample_hold", "tran"),
    ("SKY130", "nand_nor", "delay"),
    ("GF180MCU", "cascode_mirror", "dc"),
    ("GF180MCU", "ldo", "dc"),
    ("GF180MCU", "differential_cascode", "ac"),
    ("GF180MCU", "miller_opamp", "ac"),
    ("GF180MCU", "charge_pump", "tran"),
    ("GF180MCU", "tapered_buffer", "delay"),
    ("SG13G2", "differential", "dc"),
    ("SG13G2", "biased_follower", "dc"),
    ("SG13G2", "p_input_ota", "ac"),
    ("SG13G2", "lna", "ac"),
    ("SG13G2", "mux", "delay"),
    ("SG13G2", "ring_5stage", "ring"),
];

fn supply(pdk: &str) -> f64 {
    match pdk {
        "SKY130" => 1.8,
        "GF180MCU" => 3.3,
        "SG13G2" => 1.2,
        _ => panic!("unknown PDK {pdk}"),
    }
}

fn matrix() -> Json {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/v012_public_designs");
    let path = dir.join("goldens.json");
    let sums = fs::read_to_string(dir.join("SHA256SUMS")).unwrap();
    assert_eq!(sums, format!("{GOLDEN_SHA256}  goldens.json\n"));
    assert_eq!(OsdiLibrary::file_sha256(&path).unwrap(), GOLDEN_SHA256);
    let text = fs::read_to_string(path).unwrap();
    assert!(text.len() + sums.len() < 600_000);
    let data = json::parse(&text);
    assert_eq!(data["cases"].array().len(), 270);
    data
}

fn inputs(data: &Json) -> &BTreeMap<String, Json> {
    let Json::Object(files) = &data["sha256"] else {
        panic!("missing bundle pins")
    };
    files
}

#[test]
fn offline_golden_integrity() {
    let data = matrix();
    assert_eq!(data["ngspice"].string(), "/usr/local/bin/ngspice");
    assert_eq!(data["ngspice_sha256"].string(), NGSPICE_SHA256);
    assert!(data["version_lines"].array()[1]
        .string()
        .starts_with("** ngspice-47 "));
    let files = inputs(&data);
    assert_eq!(files.len(), 29);
    assert!(files.contains_key(BSIM) && files.contains_key(PSP));
    for digest in files.values().map(Json::string) {
        assert_eq!(digest.len(), 64);
        assert!(digest.bytes().all(|b| b.is_ascii_hexdigit()));
    }
    assert_eq!(data["first_and_step_s"].number(), 1e-11);
    for (kind, columns) in [
        ("dc", ["source_V", "Vout_V", "Idd_A"]),
        ("ac", ["frequency_Hz", "gain_dB", "phase_deg"]),
    ] {
        assert!(data["columns"][kind]
            .array()
            .iter()
            .map(Json::string)
            .eq(columns));
    }

    let mut expected = BTreeMap::new();
    for (pdk, design, kind) in DESIGNS {
        for corner in ["tt", "ss", "ff", "sf", "fs"] {
            for temp in [-40, 27, 125] {
                expected.insert(format!("{pdk}/{design}/{corner}/{temp}"), kind);
            }
        }
    }
    for case in data["cases"].array() {
        let deck: Vec<_> = case["deck"].array().iter().map(Json::string).collect();
        let name = deck[0];
        let kind = case["kind"].string();
        assert_eq!(expected.remove(name), Some(kind), "{name}");
        let [pdk, _, corner, temp] = name.split('/').collect::<Vec<_>>().try_into().unwrap();
        assert!(deck.contains(&format!(".temp {temp}").as_str()), "{name}");
        let vdd = supply(pdk);
        assert!(deck.contains(&format!("Vdd dd 0 {vdd}").as_str()), "{name}");
        let (suffix, device) = match pdk {
            "SKY130" => (format!("__{corner}.corner.spice"), "sky130_fd_pr__"),
            "GF180MCU" => {
                let section = if corner == "tt" { "typical" } else { corner };
                (format!("sm141064.ngspice {section}"), "mos_3p3 ")
            }
            _ => (format!("cornerMOSlv.lib mos_{corner}"), "sg13_lv_"),
        };
        assert!(deck.iter().any(|s| s.ends_with(&suffix)), "{name}");
        assert!(
            deck.iter()
                .any(|s| s.starts_with(['X', 'M']) && s.contains(device)),
            "{name}"
        );
        for line in deck
            .iter()
            .filter(|s| s.starts_with(".lib ") || s.starts_with(".include "))
        {
            assert!(
                files.contains_key(line.split_whitespace().nth(1).unwrap()),
                "{name}"
            );
        }
        validate_reference(case, name, kind, deck.last().unwrap(), vdd);
    }
    assert!(expected.is_empty(), "missing {expected:?}");
}

fn validate_reference(case: &Json, name: &str, kind: &str, analysis: &str, vdd: f64) {
    match kind {
        "dc" | "ac" => {
            let points = case["points"].array();
            for point in points {
                assert_eq!(point.array().len(), 3, "{name}");
                assert!(
                    point.array().iter().all(|x| x.number().is_finite()),
                    "{name}"
                );
            }
            if kind == "dc" {
                assert_eq!(points.len(), 9, "{name}");
                assert!(analysis.starts_with(".dc "), "{name}");
                let [start, stop, step]: [f64; 3] = analysis
                    .split_whitespace()
                    .skip(2)
                    .map(|x| x.parse().unwrap())
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap();
                assert!((points[8].at(0) - stop).abs() < 1e-12, "{name}");
                for (i, p) in points.iter().enumerate() {
                    assert!((p.at(0) - start - step * i as f64).abs() < 1e-12, "{name}");
                    assert!(p.at(2) > 0., "{name}");
                }
                assert!((points[8].at(1) - points[0].at(1)).abs() > 1e-3, "{name}");
            } else {
                assert_eq!(analysis, ".ac dec 2 10k 10g", "{name}");
                assert_eq!(points.len(), 13, "{name}");
                for (i, p) in points.iter().enumerate() {
                    let hz = 10_f64.powf(4. + i as f64 / 2.);
                    assert!(
                        (p.at(0) / hz - 1.).abs() < 1e-12 && p.at(2).abs() <= 180.,
                        "{name}"
                    );
                }
                assert!(
                    points.iter().any(|p| p.at(1) > 0.),
                    "{name}: no voltage gain"
                );
            }
        }
        "tran" | "delay" | "ring" => {
            assert_eq!(analysis, ".tran 1p 2n 0 1p", "{name}");
            let samples = case["vout_V"].array();
            assert_eq!(samples.len(), 200, "{name}");
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for v in samples.iter().map(Json::number) {
                assert!(v.is_finite(), "{name}");
                lo = lo.min(v);
                hi = hi.max(v);
            }
            assert!(hi - lo > 0.1, "{name}: flat waveform");
            if kind != "tran" {
                assert!(lo < 0.1 * vdd && hi > 0.9 * vdd, "{name}");
            }
            if kind == "delay" {
                for label in ["tPLH_s", "tPHL_s"] {
                    let delay = case[label].number();
                    assert!(delay > 0. && delay < 1e-9, "{name} {label}");
                }
            } else if kind == "ring" {
                let hz = case["frequency_Hz"].number();
                assert!(hz.is_finite() && hz > 0., "{name}");
            }
        }
        _ => panic!("{name}: invalid analysis"),
    }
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
        eprintln!("Skipping live public designs, neither ZAMS_TIER3_DIR nor {home} is set");
        return None;
    };
    let bundle = zams_cli::env_compat::OSDI_DIR
        .absolute_path()
        .unwrap()
        .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/osdi"));
    // Check both bundle roots before verifying the pins, as in v012_pdk_matrix.
    let mut files = Vec::new();
    for (name, digest) in inputs(data) {
        let root = if name.starts_with("osdi/") {
            &bundle
        } else {
            &tier3
        };
        let path = root.join(name);
        if !path.is_file() {
            assert!(
                !required,
                "ZAMS_REQUIRE_PDK_BUNDLES=1 missing bundle input {}",
                path.display()
            );
            eprintln!("Skipping live public designs, missing {}", path.display());
            return None;
        }
        files.push((path, digest));
    }
    for (path, digest) in files {
        assert_eq!(
            OsdiLibrary::file_sha256(&path).unwrap(),
            digest.string(),
            "{}",
            path.display()
        );
    }
    let dir =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("v012-public-{}", std::process::id()));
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
    let missing = Path::new(env!("CARGO_TARGET_TMPDIR")).join("v012-public-missing");
    for variable in ["ZAMS_OSDI_DIR", "ZAMS_TIER3_DIR"] {
        let out = Command::new(env::current_exe().unwrap())
            .args([
                "--exact",
                "v012_public_designs::real_public_designs",
                "--nocapture",
            ])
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

fn simulate(dir: &Path, stem: &str, name: &str, kind: &str, threads: &str) -> String {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    match kind {
        // The raw destination enables multiple simultaneous DC probes.
        "dc" => cmd.args([
            "dc",
            "--probe",
            "v(out),i(vdd)",
            "--raw-out",
            &format!("{stem}.raw"),
        ]),
        "ac" => cmd.args(["ac", "--probe", "v(out)"]),
        "tran" | "ring" => cmd.args(["tran", "--probe", "v(out)"]),
        "delay" => cmd.args(["tran", "--probe", "v(out),v(in)"]),
        _ => panic!("{name}: invalid analysis"),
    };
    let out = cmd
        .current_dir(dir)
        .args([
            "--netlist",
            &format!("{stem}.sp"),
            "--osdi",
            if name.starts_with("SG13G2/") {
                PSP
            } else {
                BSIM
            },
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

fn crossings(
    rows: &[Vec<f64>],
    column: usize,
    level: f64,
    rising: bool,
) -> impl Iterator<Item = f64> + '_ {
    rows.windows(2).filter_map(move |pair| {
        let (a, b) = (&pair[0], &pair[1]);
        let (x, y) = (a[column], b[column]);
        if (rising && x < level && y >= level) || (!rising && x >= level && y < level) {
            Some(a[0] + (b[0] - a[0]) * (level - x) / (y - x))
        } else {
            None
        }
    })
}

#[derive(Default)]
struct Errors {
    volts: f64,
    relative: f64,
    db: f64,
    degrees: f64,
}

fn check(max: &mut f64, error: f64, limit: f64, name: &str, label: &str, x: f64) {
    assert!(
        error.abs() <= limit,
        "{name} {label} at {x}: error {error} exceeds {limit}"
    );
    *max = max.max(error.abs());
}

impl Errors {
    fn compare(&mut self, case: &Json, csv: &str) {
        let name = case["deck"].array()[0].string();
        let kind = case["kind"].string();
        let mut lines = csv.lines();
        let header = match kind {
            "dc" => "source_value,v(out),i(vdd)",
            "ac" => "frequency_hz,real(v(out)),imag(v(out)),magnitude,phase_deg",
            "delay" => "time_s,v(out),v(in)",
            _ => "time_s,v(out)",
        };
        assert_eq!(lines.next(), Some(header), "{name}");
        let width = header.split(',').count();
        let rows: Vec<Vec<f64>> = lines
            .map(|line| {
                let row: Vec<f64> = line.split(',').map(|s| s.parse().unwrap()).collect();
                assert_eq!(row.len(), width, "{name}");
                assert!(row.iter().all(|v| v.is_finite()), "{name}: {line}");
                row
            })
            .collect();
        if kind == "dc" || kind == "ac" {
            let points = case["points"].array();
            assert_eq!(rows.len(), points.len(), "{name}");
            for (row, p) in rows.iter().zip(points) {
                let x = row[0];
                assert!(
                    (x - p.at(0)).abs() <= 1e-12 * x.abs().max(1.),
                    "{name}: grid {x}"
                );
                if kind == "dc" {
                    check(&mut self.volts, row[1] - p.at(1), 2e-3, name, "Vout", x);
                    // Idd enters the circuit through the supply's negative branch current.
                    check(
                        &mut self.relative,
                        -row[2] / p.at(2) - 1.,
                        0.01,
                        name,
                        "Idd",
                        x,
                    );
                } else {
                    let db = 20. * row[3].log10() - p.at(1);
                    let degrees = (row[4] - p.at(2) + 180.).rem_euclid(360.) - 180.;
                    check(&mut self.db, db, 0.1, name, "gain (dB)", x);
                    check(&mut self.degrees, degrees, 1., name, "phase (deg)", x);
                }
            }
            return;
        }

        assert_eq!(rows.len(), 2000, "{name}");
        let samples = case["vout_V"].array();
        assert_eq!(samples.len(), 200, "{name}");
        for (i, row) in rows.iter().enumerate() {
            let t = row[0];
            assert!(
                (t - (i + 1) as f64 * 1e-12).abs() < 1e-20,
                "{name}: grid {t}"
            );
            if (i + 1) % 10 == 0 {
                check(
                    &mut self.volts,
                    row[1] - samples[i / 10].number(),
                    2e-3,
                    name,
                    "Vout",
                    t,
                );
            }
        }
        let level = supply(name.split('/').next().unwrap()) / 2.;
        // Use the full 1 ps grid for timing, independent of the compact voltage grid.
        if kind == "ring" {
            let mut edges = crossings(&rows, 1, level, true).filter(|t| *t > 500e-12);
            let start = edges.next().expect("ring failed to start");
            let stop = edges.next().expect("no full ring cycle");
            let hz = 1. / (stop - start);
            check(
                &mut self.relative,
                hz / case["frequency_Hz"].number() - 1.,
                0.01,
                name,
                "frequency",
                start,
            );
        } else if kind == "delay" {
            for (rising, label) in [(true, "tPLH_s"), (false, "tPHL_s")] {
                let edge = |col| {
                    crossings(&rows, col, level, rising)
                        .next()
                        .unwrap_or_else(|| panic!("{name}: missing {label} crossing"))
                };
                let start = edge(2);
                let delay = edge(1) - start;
                check(
                    &mut self.relative,
                    delay / case[label].number() - 1.,
                    0.01,
                    name,
                    label,
                    start,
                );
            }
        }
    }
}

#[test]
fn real_public_designs() {
    let data = matrix();
    let Some(bench) = installed(&data) else {
        return;
    };
    let cases = data["cases"].array();
    let dir = &bench.0;
    // Interleave designs among workers to balance the heavier transient solves.
    // Each worker owns its SPICE and raw paths, and replays one case at a time.
    let jobs = thread::available_parallelism().unwrap().get().min(8);
    let reports = thread::scope(|scope| {
        let handles: Vec<_> = (0..jobs)
            .map(|id| {
                scope.spawn(move || {
                    let stem = format!("dut{id}");
                    let mut errors = Errors::default();
                    let mut passed = 0;
                    for case in cases.iter().skip(id).step_by(jobs) {
                        let deck: Vec<_> = case["deck"].array().iter().map(Json::string).collect();
                        let name = deck[0];
                        let kind = case["kind"].string();
                        fs::write(
                            dir.join(format!("{stem}.sp")),
                            format!("{}\n.end\n", deck.join("\n")),
                        )
                        .unwrap();
                        let one = simulate(dir, &stem, name, kind, "1");
                        let four = simulate(dir, &stem, name, kind, "4");
                        // Round-trip decimals preserve every bit including signed zero.
                        // Compare every probe and print time before extracting metrics.
                        assert!(one == four, "{name}: expected 0 ULP between 1T and 4T");
                        errors.compare(case, &one);
                        passed += 1;
                    }
                    (passed, errors)
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().unwrap())
            .collect::<Vec<_>>()
    });
    let mut worst = Errors::default();
    let mut total = 0;
    for (passed, errors) in reports {
        total += passed;
        worst.volts = worst.volts.max(errors.volts);
        worst.relative = worst.relative.max(errors.relative);
        worst.db = worst.db.max(errors.db);
        worst.degrees = worst.degrees.max(errors.degrees);
    }
    assert_eq!(total, 270);
    println!("{total}/270 passed, 1T == 4T (0 ULP). Max errors: {:.5} mV, {:.5}% current/delay/frequency, {:.5} dB, {:.5} deg", worst.volts*1e3,worst.relative*100.,worst.db,worst.degrees);
}
