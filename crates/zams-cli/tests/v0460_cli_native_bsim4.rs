//! Exercise BSIM4 provider selection at the CLI boundary.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "support/cold_cli.rs"]
mod cold_cli;
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[allow(dead_code)]
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "support/result.rs"]
mod result;

use cold_cli::Bench;
use std::{fs, path::Path, process::Command};
use zams_cli::env_compat::{set_child_temp_dir, OSDI_DIR};

const INVERTER: &str = "Vin in 0 PWL(0 0 10p 0 50p 1.8 150p 1.8 190p 0) AC 1
Mp out in dd dd mp l=160n w=1.1u
Mn out in 0 0 mn l=160n w=1.1u
Cout out 0 4f
.dc Vin 0 1.8 .3
.tran 2p 300p";

// Hold the first stage low through the bias solve, then release it once.
const RING: &str = "Vin start 0 PWL(0 1.8 10p 1.8 20p 0) AC 1
.subckt inv in out dd
Mp out in dd dd mp l=160n w=1.1u
Mn out in 0 0 mn l=160n w=1.1u
Cout out 0 4f
.ends
X1 z out dd inv
X2 out a dd inv
X3 a z dd inv
Mstart out start 0 0 mn l=160n w=1.1u m=10
.dc Vin 1.8 1.2 -.1
.tran 2p 1n";

fn deck(level: u8, cell: &str) -> String {
    format!(
        ".model mn nmos level={level} vth0=.5 k1=.53 k2=-.0186
.model mp pmos level={level} vth0=-.5 k1=.53 k2=-.0186
Vdd dd 0 1.8
{cell}
.ac dec 1 1k 100g
.meas tran bottom min v(out)
.meas tran peak max v(out)"
    )
}

fn isolated(b: &Bench, args: &[&str]) -> Command {
    let mut cmd = b.command(args);
    set_child_temp_dir(&mut cmd, &b.0);
    cmd.env(OSDI_DIR.primary_name(), b.0.join("engines"));
    cmd
}

fn mock_mos4(b: &Bench) {
    let dir = b.0.join("engines");
    fs::create_dir(&dir).unwrap();
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c"),
        &dir.join("other.osdi"),
        &[],
    );
}

fn run(b: &Bench, analysis: &str, extra: &[&str], exit: i32) -> String {
    let mut cmd = isolated(
        b,
        &[
            analysis,
            "--netlist",
            "case.sp",
            "--probe",
            "v(out)",
            "--json",
        ],
    );
    let out = cmd.args(extra).output().unwrap();
    assert_eq!(out.status.code(), Some(exit), "{cmd:?}: {out:?}");
    let text = String::from_utf8(out.stdout).unwrap();
    let report = json::parse(&text);
    assert_eq!(report["schema"].string(), "zams.result/3");
    assert_eq!(report["exit_code"].number(), f64::from(exit));
    text
}

fn waveform(b: &Bench, analysis: &str, extra: &[&str]) -> (String, String) {
    let mut args = vec!["-o", "wave.csv"];
    args.extend_from_slice(extra);
    let report = run(b, analysis, &args, 0);
    let csv = b.text("wave.csv");
    fs::remove_file(b.0.join("wave.csv")).unwrap();
    (report, csv)
}

fn erc(b: &Bench, extra: &[&str], exit: i32) -> json::Json {
    let mut cmd = isolated(b, &["check", "--erc", "case.sp", "--json"]);
    let out = cmd.args(extra).output().unwrap();
    assert_eq!(out.status.code(), Some(exit), "{cmd:?}: {out:?}");
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(report["exit_code"].number(), f64::from(exit));
    if exit == 0 {
        assert_eq!(report["summary"]["violations"].number(), 0.);
        assert_eq!(report["checks"].array().len(), 8);
        for check in report["checks"].array() {
            assert_eq!(check["status"].string(), "PASS", "{check:?}");
        }
    }
    report
}

#[test]
fn single_bsim4_nodeset_selects_the_latch_state_at_dc_and_transient_startup() {
    let ff = ".subckt inv a y vdd
Mn y a 0 0 nm w=1u l=0.15u
Mp y a vdd vdd pm w=2u l=0.15u
.ends
.subckt tg a y vdd
Mn y vdd a 0 nm w=0.5u l=0.15u
Mp y 0 a vdd pm w=1u l=0.15u
.ends
.model nm nmos level=54 vth0=.5 k1=.53 k2=-.0186
.model pm pmos level=54 vth0=-.5 k1=.53 k2=-.0186
Vdd vdd 0 1.8
Xi3 s1 q vdd inv
Xi4 q s3 vdd inv
Xt4 s3 s1 vdd tg
Xi5 q d vdd inv
Xt1 d m1 vdd tg
Xi1 m1 m2 vdd inv";
    let latch = ".model n nmos level=54
.model p pmos level=54
Vdd vdd 0 1.2
Mn1 qb q 0 0 n w=1u l=0.13u
Mp1 qb q vdd vdd p w=2u l=0.13u
Mn2 x qb 0 0 n w=1u l=0.13u
Mp2 x qb vdd vdd p w=2u l=0.13u
Mn3 x vdd q 0 n w=0.5u l=0.13u
Mp3 x 0 q vdd p w=1u l=0.13u";
    let lib = zams_cli::env_compat::osdi_dir(None)
        .unwrap()
        .join("osdi/bsim4_ecl.osdi");
    let b = Bench::new();
    let solve = |analysis: &str, osdi: bool, threads: &str| {
        let mut cmd = isolated(&b, &[analysis, "case.sp", "--probe", "v(q),i(Vdd)"]);
        cmd.env("RAYON_NUM_THREADS", threads)
            .args(["--threads", threads]);
        if osdi {
            cmd.arg("--osdi").arg(&lib);
        }
        if analysis == "op" {
            cmd.args(["--raw-out", "op.raw"]);
        }
        let out = cmd.output().unwrap();
        assert!(out.status.success(), "{cmd:?} {out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    for osdi in [false, true] {
        if osdi && !lib.is_file() {
            continue;
        }
        // ngspice-47 low-state voltages and supply leakage after hint release.
        for (cell, rail, low, leakage) in [
            (ff, 1.8, 8.78e-10, 1.44e-11),
            (latch, 1.2, 3.93e-8, 1.58e-10),
        ] {
            for hint in [0., rail] {
                b.deck(&format!(
                    "{cell}\n.nodeset v(q)={hint}\n.op\n.tran 10p 100p"
                ));
                for analysis in ["dc", "op", "sim"] {
                    let csv = solve(analysis, osdi, "1");
                    assert_eq!(csv, solve(analysis, osdi, "4"));
                    let mut row = csv.lines().nth(1).unwrap().rsplit(',');
                    let idd = row.next().unwrap().parse::<f64>().unwrap();
                    let q = row.next().unwrap().parse::<f64>().unwrap();
                    if hint == 0. {
                        assert!((q / low - 1.).abs() < 0.01, "{analysis} osdi={osdi} {csv}");
                    } else {
                        assert!((q - rail).abs() < 1e-7, "{analysis} osdi={osdi} {csv}");
                    }
                    assert!(
                        (idd / leakage + 1.).abs() < 0.01,
                        "{analysis} osdi={osdi} {csv}"
                    );
                }
            }
        }
    }
}

#[test]
fn bsim4_validates_versions_and_reports_equation_fallback() {
    let b = Bench::new();
    for version in [
        "99",
        "3.9",
        "5.0",
        "4.0",
        "4.5",
        "4.6.5",
        "4.7",
        "4.8",
        "\"4.8.3\"",
    ] {
        b.deck(&format!(
            "V1 out 0 1\nM1 out out 0 0 nm w=1u l=200n\n.model nm nmos level=54 version={version}"
        ));
        let output = isolated(&b, &["op", "case.sp"]).output().unwrap();
        let err = String::from_utf8_lossy(&output.stderr);
        if matches!(version, "99" | "3.9" | "5.0") {
            assert_eq!(output.status.code(), Some(3), "{output:?}");
            assert!(err.contains("BSIM4 version="), "{err}");
        } else {
            assert!(output.status.success(), "{version}: {output:?}");
            assert_eq!(
                err.contains("4.8.3 equations"),
                !version.contains("4.8"),
                "{version}: {err}"
            );
            if !version.contains("4.8") {
                assert!(
                    err.contains(&format!("warning: BSIM4 version={version}")),
                    "{err}"
                );
            }
        }
    }
}

#[test]
fn bsim4_scientific_versions_use_the_numeric_release() {
    let b = Bench::new();
    let op = |version: &str| {
        b.deck(&format!(
            "Vd d 0 -1\nM1 d d 0 0 p l=0.66u w=5u\n.model p pmos level=54\n+ version = {version}"
        ));
        isolated(&b, &["op", "case.sp"]).output().unwrap()
    };
    for (token, release) in [
        ("4.500000e+0", "4.5"),
        ("465E-2", "4.65"),
        ("48.3e-1", "4.83"),
    ] {
        let out = op(token);
        assert!(out.status.success(), "{token}: {out:?}");
        let reference = op(release);
        assert_eq!(out.stdout, reference.stdout);
        assert_eq!(out.stderr, reference.stderr);
    }
    for token in [
        "abc", "NaN", "inf", "3.3", "5.0", "-4.5", "4.5e+", "4.5e999", "4.49e0", "4.9e0",
    ] {
        assert_eq!(op(token).status.code(), Some(3), "{token}");
    }
}

#[test]
fn cold_home_bsim4_inverter_passes_all_erc_rules() {
    let b = Bench::new();
    // Cover the default 1 ns duration window after switching.
    b.deck(&deck(
        54,
        &INVERTER.replace(".tran 2p 300p", ".tran 10p 2n"),
    ));
    erc(&b, &[], 0);

    // Only the two BSIM4 gates contribute capacitance at the input.
    let report = erc(
        &b,
        &["--rules", "dyn_nodecap", "--node", "in", "--cap-max", "0"],
        1,
    );
    let hit = &report["checks"].array()[1];
    assert_eq!(hit["object"].string(), "in");
    assert!(hit["value"].number() > 0.);
}

#[test]
fn builtin_bsim4_shared_pins_match_ac_in_nodecap_and_captab() {
    let b = Bench::new();
    b.deck(
        ".model mn nmos level=54 vth0=.5 k1=.53 k2=-.0186 rsh=25
Vg g 0 1.2
Vd1 d1 0 0.6
Vd2 d2 0 0.8
M1 d1 g 0 0 mn w=1.1u l=160n nrd=2 nrs=1 ad=0.25p
M2 d2 g 0 0 mn w=2u l=160n nrd=3 nrs=2 ad=0.5p
M3 d2 g 0 0 mn w=1u l=160n nrd=1 nrs=2 ad=0.3p
C1 d2 0 1f
.tran 10p 30p",
    );
    let run = |args: &[&str]| {
        let out = isolated(&b, args).output().unwrap();
        assert!(out.status.success(), "{args:?} {out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let text = run(&["op", "case.sp", "--info", "captab"]);
    assert!(!text.contains("built-in BSIM4"), "{text}");
    let table = json::parse(&text);
    assert!(table["rows"].array().is_empty());
    assert!(table["omitted"].array().is_empty());
    for node in ["g", "d1", "d2"] {
        // Independent diagonal from the imaginary supply current at 10 Hz.
        let source = format!("v{node}");
        let csv = run(&[
            "ac",
            "case.sp",
            "--source",
            &source,
            "--probe",
            &format!("i({source})"),
            "--start",
            "10",
        ]);
        let im: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(2)
            .unwrap()
            .parse()
            .unwrap();
        let ac = -im / (10. * std::f64::consts::TAU);
        assert!(ac > 0., "{node} {csv}");
        let report = erc(
            &b,
            &["--rules", "dyn_nodecap", "--node", node, "--cap-max", "0"],
            1,
        );
        let hit = &report["checks"].array()[1];
        assert_eq!(hit["object"].string(), node);
        let pairs = table["pairs"]
            .array()
            .iter()
            .map(|p| {
                if p["i"].string() == node {
                    p["total"].number()
                } else if p["j"].string() == node {
                    p["total_ji"].number()
                } else {
                    0.
                }
            })
            .sum::<f64>();
        for value in [hit["value"].number(), pairs] {
            assert!(
                (value - ac).abs() < 1e-7 * ac,
                "{node}: {value:e} vs {ac:e}"
            );
        }
    }
}

#[test]
fn cold_home_mixed_mos1_and_bsim4_inverter_keeps_polarity() {
    let b = Bench::new();
    // The PMOS comes first, but the only MOS1 stamp is the NMOS.
    let mixed = deck(54, INVERTER).replace(
        ".model mn nmos level=54 vth0=.5 k1=.53 k2=-.0186",
        ".model mn nmos level=1 vto=.5 kp=150u",
    );
    b.deck(&mixed);
    erc(&b, &["--t-min", "100p"], 0);
    let sim = json::parse(&run(&b, "sim", &[], 0));
    let measures = &sim["runs"].array()[0]["measurements"];
    assert!(measures["bottom"].number() < 0.1);
    assert!(measures["peak"].number() > 1.7);

    // A reduced input swing should trip only the BSIM4 pull-up.
    b.deck(&mixed.replace("50p 1.8 150p 1.8", "50p 1.0 150p 1.0"));
    let report = erc(&b, &["--rules", "level_shifter"], 1);
    assert_eq!(report["summary"]["violations"].number(), 1.);
    let hit = &report["checks"].array()[1];
    assert_eq!(hit["object"].string(), "mp");
    assert_eq!(hit["max"].number(), 0.5);

    // Grounding the PMOS body forward-biases its source junction.
    b.deck(&mixed.replace("dd dd mp", "dd 0 mp"));
    let report = erc(&b, &["--rules", "bulk_diode"], 1);
    assert_eq!(report["summary"]["violations"].number(), 1.);
    let hit = &report["checks"].array()[1];
    assert_eq!(hit["object"].string(), "mp");
    assert_eq!(hit["value"].number(), 1.8);
}

#[test]
fn cold_home_mixed_dc_paths_follow_the_conducting_device() {
    let b = Bench::new();
    for (gate, conducting) in [("0", "mp"), ("1.8", "mn")] {
        b.deck(&format!(
            ".model mp pmos level=54 vth0=-.5 k1=.53 k2=-.0186
.model mn nmos level=1 vto=.5 kp=150u
Vdd dd 0 1.8
Vin in 0 {gate}
Mp 0 in dd dd mp l=160n w=1.1u
Mn dd in 0 0 mn l=160n w=1.1u
.tran 50p 2n"
        ));
        let report = erc(&b, &["--rules", "dyn_dcpath", "--i-min", "10u"], 1);
        assert_eq!(report["summary"]["violations"].number(), 1.);
        assert_eq!(report["checks"].array()[1]["object"].string(), conducting);
    }
}

#[test]
fn cold_home_erc_uses_the_declaring_models_nominal_temperature() {
    let b = Bench::new();
    b.deck(
        ".option tnom=27 temp=42
.subckt pull d g
.option tnom=65
.model nch nmos level=54 vth0=.5 k1=.53 k2=-.0186
Mn d g 0 0 nch l=160n w=1.1u
.ends
Vdd dd 0 1.8
Vin in 0 1.2
Rdd dd out 1k
X0 out in pull
.tran 20p 2n",
    );
    // Both elements carry about 276 uA. A probe using the global TNOM
    // would see only 250 uA and break the path at the transistor.
    let report = erc(&b, &["--rules", "dyn_dcpath", "--i-min", "260u"], 1);
    let hits: Vec<_> = report["checks"].array()[1..]
        .iter()
        .map(|hit| hit["object"].string())
        .collect();
    assert_eq!(hits, ["rdd", "x0.mn"]);
}

#[test]
fn cold_home_doctor_attributes_mixed_drain_currents() {
    let b = Bench::new();
    // Force a failed solve so the doctor publishes the last KCL residual.
    b.deck(
        ".model mn nmos level=1 vto=.5 kp=150u
.model mp pmos level=54 vth0=-.5 k1=.53 k2=-.0186
Vdd dd 0 1.8
Mp out 0 dd dd mp l=160n w=1.1u
Mn out dd 0 0 mn l=160n w=1.1u
Bfault out 0 i=if(v(out)>0.5,1,-1)
.op",
    );
    let out = isolated(&b, &["why", "convergence", "case.sp", "--json"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(4), "{out:?}");
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let row = report["summary"]["residuals"]
        .array()
        .iter()
        .find(|r| r["node"].string() == "out")
        .unwrap();
    let current = |name| {
        row["devices"]
            .array()
            .iter()
            .find(|d| d["name"].string() == name)
            .unwrap()["current"]
            .number()
    };
    assert!(current("mp") < 0. && current("mn") > 0.);
    let sum = current("mp") + current("mn") + current("bfault");
    assert!((sum - row["residual"].number()).abs() < 1e-12);
}

fn deterministic(b: &Bench, analysis: &str) -> Vec<Vec<f64>> {
    let record = |threads| {
        let mut args = vec!["--threads", threads];
        if analysis == "sim" {
            args.extend(["--wave-out", "wave.zwf"]);
        }
        let (report, csv) = waveform(b, analysis, &args);
        // sim CSV starts at the first print time. Query both formats from
        // the recording to compare the full trajectory, including the bias.
        let samples = (analysis == "sim").then(|| {
            let query = |path| {
                let out = isolated(
                    b,
                    &["wave", "query", "wave.zwf", "--probe", "v(out)", "-o", path],
                )
                .output()
                .unwrap();
                assert!(out.status.success(), "{out:?}");
                let data = b.text(path);
                fs::remove_file(b.0.join(path)).unwrap();
                data
            };
            let samples = (query("samples.json"), query("samples.csv"));
            fs::remove_file(b.0.join("wave.zwf")).unwrap();
            samples
        });
        (report, csv, samples)
    };
    let (one, csv, samples) = record("1");
    let (four, parallel, parallel_samples) = record("4");
    assert_eq!(csv, parallel, "{analysis}");
    assert_eq!(samples, parallel_samples);
    // The result contract records the requested worker count. Compare all
    // bytes on both sides of that field, including the CSV artifact digest.
    let report = json::parse(&one);
    assert_eq!(report["provenance"]["threads"].number(), 1.);
    assert_eq!(json::parse(&four)["provenance"]["threads"].number(), 4.);
    assert_eq!(report["determinism"]["thread_count"].number(), 1.);
    assert_eq!(
        json::parse(&four)["determinism"]["thread_count"].number(),
        4.
    );
    assert_eq!(one, result::serial_provenance(&four));
    let run = &report["runs"].array()[0];
    let parse_csv = |csv: &str| {
        csv.lines()
            .skip(1)
            .map(|line| {
                line.split(',')
                    .map(|s| s.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let (rows, waveform) = if let Some((json, recorded)) = &samples {
        let full = parse_csv(recorded);
        assert_eq!(parse_csv(&csv), full[1..]);
        (full, Some(json::parse(json)))
    } else {
        (parse_csv(&csv), None)
    };
    assert!(rows.iter().flatten().all(|v| v.is_finite()));
    let table = if let Some(waveform) = &waveform {
        assert_eq!(run["t_last"].number(), run["tstop"].number());
        assert!(run["measurements"]["bottom"].number() < 0.3);
        assert!(run["measurements"]["peak"].number() > 1.5);
        assert_eq!(rows[0][0], 0.);
        &waveform["runs"].array()[0]["table"]
    } else {
        &run["table"]
    };
    let table = table["rows"].array();
    assert_eq!(table.len(), rows.len());
    for (row, values) in table.iter().zip(&rows) {
        assert!(row
            .array()
            .iter()
            .map(json::Json::number)
            .eq(values.iter().copied()));
    }
    rows
}

#[test]
fn cold_home_inverter_and_ring_dc_tran_ac() {
    let b = Bench::new();
    fs::create_dir(b.0.join("engines")).unwrap();
    for level in [54, 14] {
        for cell in [INVERTER, RING] {
            b.deck(&deck(level, cell));
            let dc = deterministic(&b, "dc");
            let tran = deterministic(&b, "sim");
            let ac = deterministic(&b, "ac");
            assert_eq!(dc.len(), 7);
            assert_eq!(ac.len(), 9);
            assert!(ac.windows(2).all(|p| p[0][0] < p[1][0]));
            assert!(ac
                .iter()
                .all(|p| p[3] > 0. && (p[1].hypot(p[2]) - p[3]).abs() < 1e-12));
            assert!(tran.windows(2).all(|p| p[0][0] < p[1][0]));
            let edges = tran
                .windows(2)
                .filter(|p| (p[0][1] > 0.9) != (p[1][1] > 0.9))
                .count();
            if cell == INVERTER {
                assert!(dc[0][1] > 1.7 && dc[6][1] < 0.1);
                assert_eq!(tran.len(), 151);
                assert_eq!(edges, 2);
            } else {
                assert!(dc[0][1] < dc[6][1] && dc[6][1] < 0.1);
                assert_eq!(tran.len(), 501);
                assert!(edges >= 3, "ring crossed mid-supply {edges} times");
            }
            let snapshot = run(&b, "sim", &["--actimes", "2p"], 0);
            let doc = json::parse(&snapshot);
            let frozen = &doc["summary"]["actimes"]["snapshots"].array()[0];
            assert_eq!(frozen["reason_code"].string(), "PASS");
            assert_eq!(frozen["ac"]["rows"].array().len(), ac.len());
        }
    }
}

#[cfg(test)]
mod offline {
    use super::*;
    use std::time::{Duration, Instant};
    use zams_cli::pdk_install::{hex, sha256_bytes};

    // Keep Zams away from any checkout-local third_party/osdi. Each Bench has
    // fresh data roots. No inherited overrides, startup files or tool search path.
    fn invoke(exe: &Path, b: &Bench, args: &[&str], threads: &str, exit: i32) -> (String, String) {
        let mut cmd = Command::new(exe);
        cmd.current_dir(&b.0)
            .env_clear()
            .env("HOME", b.0.join("home"))
            .env("XDG_CACHE_HOME", b.0.join("cache"))
            .env("PATH", b.0.join("home"))
            .args(args)
            .args(["--netlist", "case.sp", "--threads", threads])
            .stdin(std::process::Stdio::null())
            .stdout(fs::File::create(b.0.join("stdout")).unwrap())
            .stderr(fs::File::create(b.0.join("stderr")).unwrap());
        if let Some(root) = std::env::var_os("SystemRoot") {
            cmd.env("SystemRoot", root);
        }
        set_child_temp_dir(&mut cmd, &b.0);
        // File-backed output avoids blocking on a full pipe while checking the deadline.
        let mut child = cmd.spawn().unwrap();
        let start = Instant::now();
        let status = loop {
            if let Some(status) = child.try_wait().unwrap() {
                break status;
            }
            if start.elapsed() > Duration::from_secs(15) {
                let _ = child.kill();
                child.wait().unwrap();
                panic!("timeout: {args:?}");
            }
            std::thread::sleep(Duration::from_millis(2));
        };
        let log = b.text("stderr");
        assert_eq!(status.code(), Some(exit), "{args:?}: {log}");
        assert!(!log.contains("panicked"), "{log}");
        (b.text("stdout"), log)
    }

    fn trajectory(log: &str, warm: bool) -> &str {
        assert!(log.contains(&format!("cache_hit={warm} ")), "{log}");
        assert!(log.contains("verify_cold_0_ulp=true"), "{log}");
        let mut records = log
            .lines()
            .filter_map(|s| s.strip_prefix("startup_timings="));
        let record = records.next().unwrap();
        assert!(records.next().is_none());
        let timings = json::parse(record);
        assert!(matches!(&timings, json::Json::Object(o) if o.len() == 5));
        assert_eq!(timings["osdi_load_ns"].number(), 0.);
        for field in ["parse_ns", "qualify_ns", "build_ns", "solve_ns"] {
            let ns = timings[field].number();
            assert!(ns > 0. && ns.fract() == 0., "{record}");
        }
        log.split_once("trajectory_hash=")
            .unwrap()
            .1
            .split_whitespace()
            .next()
            .unwrap()
    }

    // scripts/check_offline_coldstart.sh also forbids network syscalls for
    // this entire process tree, including the analyses launched by check.
    #[test]
    fn offline_cold_start_bsim4() {
        let install = Bench::new();
        let exe = install
            .0
            .join(format!("zams{}", std::env::consts::EXE_SUFFIX));
        fs::copy(env!("CARGO_BIN_EXE_zams"), &exe).unwrap();
        let inverter = deck(54, INVERTER);
        let sky130 = format!(".lib sky130 tt\n{inverter}");
        let psp = inverter
            .replace("nmos level=54", "psp103va")
            .replace("pmos level=54", "psp103va");
        let mut dc_digest = String::new();
        for (args, count) in [
            ("op", 1),
            ("dc --probe v(out)", 7),
            ("ac --probe v(out)", 9),
            (
                "sim --probe v(out) --profile --incremental --cache-dir cache --verify-cold",
                150,
            ),
            (
                "mc --source Vin --mean .85 --sigma .05 --seed 42 --runs 9 --probe v(out)",
                9,
            ),
            (
                "check --analysis dc --probe v(out) --thread-set 1,4,8 --json",
                1,
            ),
        ] {
            let args: Vec<_> = args.split_whitespace().collect();
            let mut reference = None;
            for threads in ["1", "4", "8"] {
                let b = Bench::new();
                b.deck(&inverter);
                for warm in [false, true] {
                    let (mut output, log) = invoke(&exe, &b, &args, threads, 0);
                    if args[0] == "check" {
                        // Wall time and provenance vary. Compare the digest of every CSV byte.
                        let report = json::parse(&output);
                        assert_eq!(report["schema"].string(), "zams.result/3");
                        assert_eq!(report["status"].string(), "PASS");
                        let cases = report["summary"]["cases"].array();
                        assert_eq!(cases.len(), count);
                        let case = &cases[0];
                        assert!(matches!(case["determinism_0_ulp"], json::Json::True));
                        output = case["csv_sha256"].string().to_owned();
                        assert_eq!(output, dc_digest);
                    } else {
                        // CSV round-trips binary64, including signed zero.
                        assert_eq!(output.lines().count(), count + 1);
                        for cell in output.lines().skip(1).flat_map(|row| row.split(',')) {
                            assert!(cell.parse::<f64>().unwrap().is_finite());
                        }
                        if args[0] == "sim" {
                            output.push_str(trajectory(&log, warm));
                        }
                    }
                    assert_eq!(
                        &output,
                        reference.get_or_insert_with(|| output.clone()),
                        "{args:?} {threads}T warm={warm}"
                    );
                }
            }
            if args[0] == "dc" {
                dc_digest = hex(&sha256_bytes(reference.unwrap().as_bytes()));
            }

            let library_error = if args[0] == "check" {
                "missing input file"
            } else {
                "OSDI library"
            };
            for (body, extra, missing, reason) in [
                (
                    &inverter,
                    &["--osdi", "absent.osdi"][..],
                    "absent.osdi",
                    library_error,
                ),
                (&sky130, &[], "sky130", "zams pdk install sky130"),
                (&psp, &[], "psp103va", "zams pdk install sg13g2"),
            ] {
                let b = Bench::new();
                b.deck(body);
                let mut failed = args.clone();
                failed.extend_from_slice(extra);
                let (out, log) = invoke(&exe, &b, &failed, "4", 3);
                assert!(log.contains(missing) && log.contains(reason), "{log}");
                if args[0] == "check" {
                    assert_eq!(
                        json::parse(&out)["diagnostics"].array()[0]["code"].string(),
                        "INPUT"
                    );
                } else {
                    assert!(out.is_empty(), "{out}");
                }
            }
            if args[0] == "mc" {
                let b = Bench::new();
                b.deck(&psp);
                let mut summary = args;
                summary.extend(["--report", "summary"]);
                let (out, log) = invoke(&exe, &b, &summary, "1", 3);
                assert!(
                    out.is_empty() && log.contains("zams pdk install sg13g2"),
                    "{out} {log}"
                );
            }
        }
    }
}

#[test]
fn cold_home_defaults_to_node_voltages_without_a_provider_directory() {
    let b = Bench::new();
    b.deck(&deck(54, INVERTER));
    for (analysis, count) in [("op", 1), ("dc", 7)] {
        let mut cmd = b.command(&[analysis, "case.sp", "--json"]);
        set_child_temp_dir(&mut cmd, &b.0);
        let out = cmd.output().unwrap();
        assert!(out.status.success(), "{out:?}");
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let table = &report["runs"].array()[0]["table"];
        let vout = table["columns"]
            .array()
            .iter()
            .position(|c| c["name"].string() == "v(out)")
            .unwrap();
        let rows = table["rows"].array();
        assert_eq!(rows.len(), count);
        assert!(rows[0].array()[vout].number() > 1.7);
        if analysis == "dc" {
            assert!((rows[6].array()[0].number() - 1.8).abs() < 1e-14);
            assert!(rows[6].array()[vout].number() < 0.1);
        }
    }
}

#[test]
fn spectre_spice_levels_use_builtin_bsim4_for_bias_loops_and_erc() {
    let b = Bench::new();
    let run = |args: &[&str], code| {
        let out = isolated(&b, args).output().unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?}: {out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    for level in [14, 54] {
        let text = format!(
            "// Inverter
simulator lang=spice
.model mn nmos level={level} vth0=.5 k1=.53 k2=-.0186
.model mp pmos level={level} vth0=-.5 k1=.53 k2=-.0186
simulator lang=spectre
Vdd (dd 0) vsource dc=1.8
Vin (in 0) vsource type=pwl wave=[0 0 10p 0 50p 1.8 150p 1.8 190p 0]
Vb (nb 0) vsource dc=0
Mp (out in dd dd) mp l=160n w=1.1u
Mn (out in 0 nb) mn l=160n w=1.1u
Cout (out 0) capacitor c=4f
tt tran step=10p stop=2n
op1 dc"
        );
        let file = b.0.join("inv.scs");
        fs::write(&file, &text).unwrap();
        for analysis in ["op", "dc"] {
            let result = run(&[analysis, "inv.scs"], 0);
            let mut rows = result.lines();
            let out = rows
                .next()
                .unwrap()
                .split(',')
                .position(|s| s == "v(out)")
                .unwrap();
            let v: f64 = rows
                .next()
                .unwrap()
                .split(',')
                .nth(out)
                .unwrap()
                .parse()
                .unwrap();
            assert!(v > 1.7 && v <= 1.8, "{result}");
        }
        run(&["stb", "--loops", "inv.scs"], 0);
        let erc = ["check", "--erc", "inv.scs"];
        assert!(run(&erc, 0).contains("PASS bulk_diode"));
        fs::write(file, text.replace("vsource dc=0", "vsource dc=1")).unwrap();
        assert!(run(&erc, 1).contains("FAIL bulk_diode"));
    }
}

#[test]
fn builtin_bsim4_savecurrents_reports_each_pin_before_node_merging() {
    let b = Bench::new();
    let body = ".model n nmos level=54 vth0=.45
Vdd dd 0 1.8
Vg g 0 .9
Rd dd d 5k
M1 d g 0 0 n l=.18u w=1u
.options savecurrents
.op";
    b.deck(body);
    let op = b.ok(&["op", "case.sp"]);
    let (header, row) = op.trim().split_once('\n').unwrap();
    assert_eq!(
        header,
        "v(d),v(dd),v(g),i(vdd),i(vg),i(@m1[id]),i(@m1[ig]),i(@m1[is]),i(@m1[ib])"
    );
    let values: Vec<f64> = row.split(',').map(|s| s.parse().unwrap()).collect();
    assert!((values[5] - 104.927e-6).abs() < 1e-9, "{op}");
    assert!((values[5] + values[3]).abs() < 1e-11, "{op}");
    assert_eq!(values[6], -values[4]);
    assert!(values[7] < 0.);
    assert!(values[5..].iter().sum::<f64>().abs() < 1e-15, "{op}");

    // Include a short final SIMD group and private access nodes. The
    // source current must balance all drains at each bias, including M9.
    let mut array = String::from(".model n nmos level=14 vth0=.45 rsh=10\nVd d 0 1.2\nVg g 0 .8\n");
    for i in 1..=9 {
        array.push_str(&format!("M{i} d g 0 0 n l=.18u w=1u m={i} nrd=1 nrs=1\n"));
    }
    b.deck(&format!("{array}.options savecurrents\n.dc Vg .7 .9 .1"));
    let dc = b.ok(&["dc", "case.sp"]);
    let mut lines = dc.lines();
    let names = lines.next().unwrap().split(',').collect::<Vec<_>>();
    let col = |key: &str| names.iter().position(|&n| n == key).unwrap();
    let rows = lines.collect::<Vec<_>>();
    assert_eq!(rows.len(), 3);
    for row in rows {
        let x: Vec<f64> = row.split(',').map(|s| s.parse().unwrap()).collect();
        let drain = |i| x[col(&format!("i(@m{i}[id])"))];
        assert!(
            drain(1) > 0. && (drain(9) - 9. * drain(1)).abs() < 1e-11,
            "{row}"
        );
        assert!(
            (x[col("i(vd)")] + (1..=9).map(drain).sum::<f64>()).abs() < 1e-10,
            "{row}"
        );
    }
}

fn current_row<'a>(header: &'a str, row: &str) -> std::collections::BTreeMap<&'a str, f64> {
    header
        .split(',')
        .zip(row.split(',').map(|s| s.parse().unwrap()))
        .collect()
}

#[test]
fn builtin_bsim4_savecurrents_follow_polarity_and_reversed_vds_at_all_worker_counts() {
    let b = Bench::new();
    // Independent rail points can run concurrently. Each gate sweep reuses
    // the same circuit after sampling the previous bias.
    b.deck(
        ".model n nmos level=54 vth0=.45
.model p pmos level=14 vth0=-.45
.param rail=1.8
.step param rail list 1.65 1.7 1.75 1.8 1.85 1.9 1.95 2
Vdd dd 0 {rail}
Vg g 0 .85
Vnf nf 0 1.2
Vnr nr 0 1.2
Vpf pf 0 .4
Vpr pr 0 .4
Mnf nf g 0 0 n l=.18u w=1u
Mpf pf g dd dd p l=.18u w=2u
Mnr 0 g nr 0 n l=.18u w=1u
Mpr dd g pr dd p l=.18u w=2u
.options savecurrents
.dc Vg .75 .95 .1",
    );
    let run = |threads| b.ok(&["dc", "case.sp", "--threads", threads]);
    let dc = run("1");
    for threads in ["4", "8"] {
        assert_eq!(dc, run(threads));
    }
    let mut lines = dc.lines();
    let header = lines.next().unwrap();
    assert_eq!(lines.clone().count(), 8 * 3);
    for row in lines {
        let x = current_row(header, row);
        for (device, sign, sensed) in [("nf", 1., 0), ("pf", -1., 0), ("nr", -1., 2), ("pr", 1., 2)]
        {
            let pins = ["id", "ig", "is", "ib"].map(|p| x[format!("i(@m{device}[{p}])").as_str()]);
            assert!(
                sign * pins[0] > 1e-6 && sign * pins[2] < -1e-6,
                "{device}: {row}"
            );
            assert!(pins.iter().sum::<f64>().abs() < 1e-15, "{device}: {row}");
            assert!(
                (pins[sensed] + x[format!("i(v{device})").as_str()]).abs() < 1e-11,
                "{device}: {row}"
            );
        }
    }
}

#[test]
fn builtin_bsim4_tran_rejects_gate_current_without_displacement_current() {
    let b = Bench::new();
    b.deck(
        ".model n nmos level=54 vth0=.45
Vd d 0 1.2
Vg g 0 PWL(0 0 1n 1.2)
M1 d g 0 0 n l=.18u w=1u
.options savecurrents
.tran .1n 2n",
    );
    let csv = b.ok(&["sim", "case.sp", "--probe", "i(@m1[ig]),i(vg)"]);
    let mut peak = 0_f64;
    for line in csv.lines().skip(1) {
        let row: Vec<f64> = line.split(',').map(|s| s.parse().unwrap()).collect();
        peak = peak.max(row[1].abs());
        assert!((row[1] + row[2]).abs() <= 1e-12, "{line}");
    }
    assert!(peak > 1e-9);
}

#[test]
fn builtin_bsim4_rejects_bad_bins_at_the_device() {
    let b = Bench::new();
    for (model, key) in [
        ("pclm=.3 lpclm=-.08", "pclm"),
        ("dvt1=.5 ldvt1=-.1", "dvt1"),
    ] {
        let deck = format!(".model n nmos level=54 vth0=.45 {model}\nVd d 0 1.2\nVg g 0 .8\nM1 d g 0 0 n l=.18u w=1u\n.op");
        b.deck(&deck);
        let out = b.run(&["op", "case.sp"], false);
        assert_eq!(out.status.code(), Some(3));
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            err.contains("case.sp:5:") && err.contains(&format!("effective {key}=-")),
            "{err}"
        );
        b.deck(&deck.replace("l=.18u", "l=1u"));
        assert!(b.ok(&["op", "case.sp"]).contains("i(vd)"));
    }
}

#[test]
fn cold_home_rejects_unsupported_model_and_instance_inputs() {
    let b = Bench::new();
    fs::create_dir(b.0.join("engines")).unwrap();
    for key in ["foo_unsupported", "nqsmod"] {
        for site in ["level=54", "Mn out in 0 0 mn"] {
            b.deck(&deck(54, INVERTER).replacen(site, &format!("{site} {key}=1"), 1));
            let text = run(&b, "sim", &["-o", "wave.csv"], 3);
            let report = json::parse(&text);
            assert!(report["runs"].array().is_empty());
            assert!(report["diagnostics"].array()[0]["message"].string().contains(
                "unknown OSDI model bsim4_ecl: unsupported built-in BSIM4 card, load bsim4_ecl.osdi"
            ), "{text}");
            assert!(!b.0.join("wave.csv").exists());
        }
    }
}

#[test]
fn installed_descriptor_takes_precedence() {
    let b = Bench::new();
    let dir = b.0.join("engines");
    fs::create_dir(&dir).unwrap();
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/pdk/router_model.c"),
        &dir.join("bsim4_ecl.osdi"),
        &[r#"-DMODEL_NAME="bsim4_ecl""#],
    );
    // The test descriptor stamps 20 S even with the gate grounded.
    b.deck(".model mn nmos level=54\nVd d 0 1\nR1 d out 1\nM1 out 0 0 0 mn\n.tran 1n 3n");
    let installed = waveform(&b, "sim", &[]);
    let explicit = waveform(&b, "sim", &["--osdi", "engines/bsim4_ecl.osdi"]);
    assert_eq!(installed, explicit);
    let rows: Vec<_> = installed.1.lines().skip(1).collect();
    assert_eq!(rows.len(), 3);
    for row in rows {
        let v = row.split_once(',').unwrap().1.parse::<f64>().unwrap();
        assert!((v - 1. / 21.).abs() < 1e-14, "{row}");
    }
    // A bad receipt must fail before any built-in fallback.
    fs::write(dir.join("bsim4_ecl.osdi.sha256"), "0".repeat(64)).unwrap();
    assert!(run(&b, "sim", &[], 3).contains("SHA-256 mismatch"));
}

#[test]
fn mixed_deck_keeps_osdi_instance_order_and_rejects_a_misnamed_provider() {
    let b = Bench::new();
    mock_mos4(&b);
    let dir = b.0.join("engines");
    let lib = dir.join("other.osdi");
    b.deck(
        ".model mn nmos level=54
.model mm mos4
Vdd out 0 1.8
Vgs g 0 1.2
M1 out g 0 0 mn l=160n w=1.1u
M2 out g 0 0 mm
.tran 1n 3n",
    );
    let result = isolated(
        &b,
        &["op", "case.sp", "--osdi", "engines/other.osdi", "--op-info"],
    )
    .output()
    .unwrap();
    assert!(result.status.success(), "{result:?}");
    let table = String::from_utf8(result.stdout).unwrap();
    assert_eq!(table.lines().count(), 2, "{table}");
    assert!(
        table
            .lines()
            .nth(1)
            .unwrap()
            .starts_with(r#""m2","mm","mos4","#),
        "{table}"
    );
    // Splitting the drain net must keep both the port and the native current.
    fs::write(
        b.0.join("drain.dspf"),
        "*|NET out 0\n*|P (out B)\n*|I (vd Vdd 1 O)\n*|I (d1 M1 d I)\n*|I (d2 M2 d I)\n\
         R1 vd out 1\nR2 d1 out 1\nR3 d2 out 1",
    )
    .unwrap();
    let result = isolated(&b, &["dc", "case.sp", "--osdi", "engines/other.osdi"])
        .args([
            "--parasitics",
            "drain.dspf",
            "--raw-out",
            "bias.raw",
            "--raw-ascii",
        ])
        .output()
        .unwrap();
    assert!(result.status.success(), "{result:?}");
    let raw = b.text("bias.raw");
    assert!(
        raw.contains("v(out)") && raw.contains("i(@m2[ids])"),
        "{raw}"
    );
    fs::rename(lib, dir.join("bsim4_ecl.osdi")).unwrap();
    assert!(run(&b, "sim", &[], 3).contains("requires loaded OSDI descriptor bsim4_ecl"));
}

#[test]
fn mixed_mos1_osdi_and_builtin_bsim4_currents_match_each_hierarchical_drain() {
    let b = Bench::new();
    mock_mos4(&b);
    b.deck(
        ".model simple nmos level=1 vto=.4 kp=100u
.model native mos4
.model built nmos level=54 vth0=.45
.subckt cell a b c d e g
M1 a g 0 0 simple l=1u w=1u
M2 b g 0 0 native l=1u w=1u
M3 c g 0 0 built l=.18u w=1u
M4 d g 0 0 native l=1u w=2u
M5 e g 0 0 built l=.18u w=3u
.ends
X1 a b c d e g cell
V1 a 0 1.2
V2 b 0 1.2
V3 c 0 .25
V4 d 0 1.2
V5 e 0 1.2
Vg g 0 .9
.options savecurrents
.save @m.x1.m4[ids] @m.x1.m2[ids]
.op",
    );
    let op = b.ok(&["op", "case.sp", "--osdi", "engines/other.osdi"]);
    let (header, row) = op.trim().split_once('\n').unwrap();
    let x = current_row(header, row);
    for i in 1..=5 {
        let param = if matches!(i, 2 | 4) { "ids" } else { "id" };
        let id = x[format!("i(@m.x1.m{i}[{param}])").as_str()];
        assert!(
            id > 1e-6 && (id + x[format!("i(v{i})").as_str()]).abs() < 1e-11,
            "{op}"
        );
    }
}
