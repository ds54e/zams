#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "analysis/mc.rs"]
mod mc;

use std::f64::consts::TAU;
use std::process::{Command, Output};

fn run(analysis: &str, deck: &str, probe: &str, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/analysis"))
        .args([analysis, "--netlist", deck, "--probe", probe])
        .args(args)
        .output()
        .unwrap()
}

fn success(output: Output) -> String {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} vs {expected}"
    );
}

#[test]
fn dc_operating_point_and_sweep_follow_the_deck() {
    let op = success(run("dc", "rc.sp", "V(OUT)", &[]));
    assert_eq!(op, "v(out)\n2\n");
    let output = success(run("dc", "divider.sp", "i(Vbias)", &["--format", "json"]));
    let data = json::parse(&output);
    assert_eq!(data["columns"].array()[1].string(), "i(vbias)");
    let rows = data["rows"].array();
    assert_eq!(rows.len(), 5);
    for (row, source) in rows.iter().zip([0.3, 0.2, 0.1, 0., -0.1]) {
        close(row.at(0), source, 1e-15);
        close(row.at(1), -source / 3000., 1e-15);
    }
    assert_eq!(rows.last().unwrap().at(0), -0.1);

    // The override stops at 0.9, the last grid point in range.
    let csv = success(run(
        "dc",
        "divider.sp",
        "v(out)",
        &[
            "--source", "VBIAS", "--start", "0", "--stop", "1", "--step", "0.3",
        ],
    ));
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("source_value,v(out)"));
    let rows: Vec<_> = lines.map(|s| s.split_once(',').unwrap()).collect();
    assert_eq!(rows.len(), 4);
    for ((input, out), source) in rows.iter().zip([0., 0.3, 0.6, 0.9]) {
        close(input.parse().unwrap(), source, 1e-15);
        close(out.parse().unwrap(), source * 2. / 3., 1e-12);
    }
}

#[test]
fn ac_complex_response_matches_an_rc_low_pass() {
    for (scale, middle) in [("lin", 505.), ("log", 100.)] {
        let output = success(run(
            "ac",
            "rc.sp",
            "v(out)",
            &[
                "--source", "Vin", "--start", "10", "--stop", "1000", "--points", "3", "--scale",
                scale, "--format", "json",
            ],
        ));
        let data = json::parse(&output);
        assert_eq!(
            data["columns"]
                .array()
                .iter()
                .map(|s| s.string())
                .collect::<Vec<_>>(),
            [
                "frequency_hz",
                "real(v(out))",
                "imag(v(out))",
                "magnitude",
                "phase_deg"
            ]
        );
        let rows = data["rows"].array();
        assert_eq!(rows.len(), 3);
        for (row, f) in rows.iter().zip([10., middle, 1000.]) {
            let wrc = TAU * f * 1e-3;
            close(row.at(0), f, 1e-12);
            close(row.at(1), 1. / (1. + wrc * wrc), 1e-12);
            close(row.at(2), -wrc / (1. + wrc * wrc), 1e-12);
            close(row.at(3), 1. / wrc.hypot(1.), 1e-12);
            close(row.at(4), -wrc.atan().to_degrees(), 1e-9);
        }
    }
}

#[test]
fn ac_linearizes_the_diode_at_its_solved_bias() {
    let csv = success(run(
        "ac",
        "diode.sp",
        "v(out)",
        &["--source", "Itest", "--start", "1"],
    ));
    let mut lines = csv.lines();
    assert_eq!(
        lines.next(),
        Some("frequency_hz,real(v(out)),imag(v(out)),magnitude,phase_deg")
    );
    let row: Vec<f64> = lines
        .next()
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(row.len(), 5);
    // A unit AC sink sees minus the diode's differential resistance.
    close(row[1], -0.025 / (1e-3 + 1e-12), 1e-6);
    close(row[2], 0., 1e-12);
    assert!(lines.next().is_none());
}

#[test]
fn mc_replays_the_seed_and_solves_every_draw() {
    let sample = |seed, sigma, format| {
        success(run(
            "mc",
            "divider.sp",
            "v(out)",
            &[
                "--source", "Vbias", "--mean", "0.75", "--sigma", sigma, "--runs", "8", "--seed",
                seed, "--format", format,
            ],
        ))
    };
    let first = sample("123", "0.05", "json");
    assert_eq!(first, sample("123", "0.05", "json"));
    assert_ne!(first, sample("124", "0.05", "json"));
    let data = json::parse(&first);
    let rows = data["rows"].array();
    assert_eq!(rows.len(), 8);
    assert!(rows.windows(2).any(|w| w[0].at(1) != w[1].at(1)));
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.at(0), i as f64);
        close(row.at(2), row.at(1) * 2. / 3., 1e-12);
    }
    let csv = sample("0", "0", "csv");
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("run,source_value,v(out)"));
    for i in 0..8 {
        assert_eq!(lines.next().unwrap(), format!("{i},0.75,0.5"));
    }
    assert!(lines.next().is_none());
}

#[test]
fn controlled_switch_settles_for_dc_ac_and_mc() {
    let run_switch = |analysis, args: &[&str]| {
        let output = success(run(analysis, "switch.sp", "v(out)", args));
        output
            .lines()
            .skip(1)
            .map(|row| {
                row.split(',')
                    .map(|v| v.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let on = 1000. / 1001.;
    let off = 1000. / 1_001_000.;
    close(run_switch("dc", &[])[0][0], on, 1e-12);
    close(
        run_switch("ac", &["--source", "Vrail", "--start", "1"])[0][1],
        on,
        1e-12,
    );
    let rows = run_switch(
        "mc",
        &[
            "--source", "Vgate", "--mean", "1", "--sigma", "0", "--runs", "2",
        ],
    );
    assert_eq!(rows.len(), 2);
    for row in rows {
        close(row[2], on, 1e-12);
    }
    let rows = run_switch(
        "dc",
        &[
            "--source", "Vgate", "--start", "1", "--stop", "0", "--step", "-0.25",
        ],
    );
    assert_eq!(rows.len(), 5);
    // On the way down the contact stays closed through the deadband.
    for (row, expected) in rows.iter().zip([on, on, on, on, off]) {
        close(row[1], expected, 1e-12);
    }
}

#[test]
fn errors_exit_nonzero_with_clean_stdout() {
    for (analysis, probe, args, diagnostic) in [
        ("dc", "v(no_such_node)", vec![], "unknown probe"),
        (
            "mc",
            "v(no_such_node)",
            vec!["--analysis", "dc", "--runs", "2"],
            "unknown probe",
        ),
        ("dc", "v(out)", vec!["--step", "0.1"], "missing --source"),
        (
            "dc",
            "v(out)",
            vec![
                "--source", "Vin", "--start", "0", "--stop", "1", "--step", "-1",
            ],
            "invalid DC sweep",
        ),
        (
            "ac",
            "v(out)",
            vec!["--source", "R1", "--start", "1"],
            "unknown independent source",
        ),
        (
            "ac",
            "v(out)",
            vec!["--source", "Vin", "--start", "nan"],
            "finite number",
        ),
        (
            "ac",
            "v(out)",
            vec![
                "--source", "Vin", "--start", "1", "--stop", "10", "--points", "1",
            ],
            "AC requires",
        ),
        (
            "mc",
            "v(out)",
            vec![
                "--source", "Vin", "--mean", "0", "--sigma", "-1", "--runs", "1",
            ],
            "--sigma",
        ),
        (
            "mc",
            "v(out)",
            vec![
                "--source", "Vin", "--mean", "0", "--sigma", "0", "--runs", "0",
            ],
            "--runs",
        ),
        ("dc", "v(out)", vec!["--format", "yaml"], "--format"),
    ] {
        let output = run(analysis, "rc.sp", probe, &args);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && stderr.contains(diagnostic),
            "{stderr}"
        );
        assert!(output.stdout.is_empty(), "{:?}", output.stdout);
    }
}

fn sim_report(deck: &str) -> json::Json {
    let output = success(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/analysis"))
            .args(["sim", "--netlist", deck, "--json-out", "-"])
            .output()
            .unwrap(),
    );
    json::parse(&output)
}

#[test]
fn swept_rc_measurements_match_charge_decay_and_restart_each_corner() {
    let report = sim_report("k4_rc.sp");
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 6);
    for (i, run) in runs.iter().enumerate() {
        let r = [1000., 2000., 1000.][i / 2];
        let temp = [-20., 80.][i % 2];
        assert_eq!(run["parameters"]["resistance"].number(), r);
        assert_eq!(run["parameters"]["temp"].number(), temp);
        assert_eq!(run["step"].number(), i as f64);
        let tau = r * 1e-6;
        let initial = 1. + temp / 100.;
        let voltage = |t: f64| initial * (-t / tau).exp();
        let (a, b) = (133e-6, 2119e-6);
        let m = &run["measurements"];
        close(m["interval"].number(), tau * 2_f64.ln(), 5e-9);
        close(m["area"].number(), tau * (voltage(a) - voltage(b)), 5e-9);
        close(
            m["effective"].number(),
            (tau * (voltage(a).powi(2) - voltage(b).powi(2)) / (2. * (b - a))).sqrt(),
            3e-6,
        );
        close(m["slope"].number(), -voltage(712.5e-6) / tau, 1.);
        if i >= 4 {
            for name in ["interval", "area", "effective", "slope"] {
                assert_eq!(m[name].number(), runs[i - 4]["measurements"][name].number());
            }
        }
    }
}

#[test]
fn critically_damped_rlc_matches_forced_response_and_slew() {
    let report = sim_report("k4_rlc.sp");
    let m = &report["measurements"];
    close(m["final_cross"].number(), 5. * TAU / 12. - 0.1, 1e-6);
    let t = 2.075_f64;
    close(
        m["gain"].number(),
        0.5 * ((1. + t) * (-t).exp() - t.cos()),
        2e-6,
    );
    let derivative = |t: f64| 0.5 * (t.sin() - t * (-t).exp());
    close(m["slew"].number(), derivative(t), 0.0004);
    close(m["slew_when"].number(), derivative(TAU / 12.), 0.0004);
}

#[test]
fn parallel_rc_branch_currents_follow_analytic_source_derivatives() {
    let report = sim_report("k4_modulated.sp");
    let t = 0.211 - 0.013;
    let (m, dm) = (TAU * t).sin_cos();
    let (s, c) = (5. * TAU * t).sin_cos();
    let (fm, dfm) = (5. * TAU * t + 0.7 * m).sin_cos();
    let up = (-t / 0.1).exp();
    let down = (-(0.211_f64 - 0.17) / 0.2).exp();
    for (name, value, slope) in [
        ("fm", fm, dfm * TAU * (5. + 0.7 * dm)),
        (
            "am",
            (1. + 0.5 * m) * s,
            TAU * (0.5 * dm * s + 5. * (1. + 0.5 * m) * c),
        ),
        ("ex", down - up, up / 0.1 - down / 0.2),
    ] {
        close(
            report["measurements"][name].number(),
            -value / 2. - 0.02 * slope,
            5e-5,
        );
    }
}

#[test]
fn dcmatch_correlated_and_sg13g2() {
    let oracle = zams_cli::env_compat::osdi_dir(None).unwrap();
    let out = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/analysis/dcmatch.py"
        ))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(oracle)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    eprint!("{}", String::from_utf8_lossy(&out.stdout));
}

#[test]
fn acmatch_rc_cancellation_and_mc() {
    let out = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .args(["-B", "-E", "-s"])
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/analysis/acmatch.py"
        ))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(concat!(env!("CARGO_MANIFEST_DIR"), "/examples/acmatch.scs"))
        .output()
        .unwrap();
    eprint!("{}", success(out));
}

#[test]
fn tranmatch_stbmatch_and_acmatch_ratios_sg13g2() {
    let out = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .args(["-B", "-E", "-s"])
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/analysis/mismatch.py"
        ))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(zams_cli::env_compat::osdi_dir(None).unwrap())
        .output()
        .unwrap();
    eprint!("{}", success(out));
}

#[test]
fn hbmatch_correlated_and_sg13g2_mc_ngspice() {
    let out = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .args(["-B", "-E", "-s"])
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/analysis/hbmatch.py"
        ))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(zams_cli::env_compat::osdi_dir(None).unwrap())
        .output()
        .unwrap();
    eprint!("{}", success(out));
}

#[test]
fn screening_exports_are_bit_exact_at_one_and_twenty_threads() {
    let out = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .args(["-I", "-B"])
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/analysis/screening.py"
        ))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .output()
        .unwrap();
    success(out);
}
