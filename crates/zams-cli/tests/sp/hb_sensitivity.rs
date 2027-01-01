use super::{close, json, success, Bench};
use std::{path::Path, process::Command};

const DIVIDER: &str = "driven divider
Vin in 0 SIN(0 2 1meg 0 0 90)
R1 in out 1
R2 out 0 1
.hb 1meg 3";

#[test]
fn default_fundamental_node_differential_and_branch() {
    let b = Bench::new();
    for (probe, sign) in [("v(out)", 1.), ("V(out,in)", -1.), ("I(Vin)", -1.)] {
        let run = |extra: &[&str]| {
            let mut flags = vec!["--sens", probe, "--json"];
            flags.extend(extra);
            success(b.analysis("hb", "divider.sp", DIVIDER, &flags))
        };
        let output = run(&[]);
        assert_eq!(output, run(&["--sens-harmonics", "1"]));
        let table = json::sweep_table(&output);
        let rows = table["rows"].array();
        assert_eq!(rows.len(), 5);
        for row in rows {
            assert_eq!(row.array()[0].string(), probe.to_ascii_lowercase());
            assert_eq!(row.at(1), 1.);
            assert_eq!(row.at(2), 1e6);
            close(row.at(5), sign * 0.5);
            close(row.at(6), 0.);
        }
        let param = |name| rows.iter().find(|r| r.array()[3].string() == name).unwrap();
        let amplitude = param("vin.amplitude");
        close(amplitude.at(7), sign * 0.25);
        close(amplitude.at(8), 0.);
        close(amplitude.at(9), 10. / std::f64::consts::LN_10);
        close(amplitude.at(10), 0.);
        let phase = param("vin.phase");
        close(phase.at(8), sign * 0.5_f64.to_radians());
        close(phase.at(10), 1.);
    }
}

#[test]
fn diode_detector_sensitivity_is_independent_of_reference_voltage() {
    let b = Bench::new();
    let run = |bias, k, mismatch| {
        let (cmd, resistance, flags) = if mismatch {
            (
                "hbmatch",
                "{agauss(100,3,3)}",
                ["--probe", "v(b,lo)", "--harmonic", "1"],
            )
        } else {
            ("hb", "100", ["--sens", "v(b,lo)", "--sens-harmonics", "1"])
        };
        let deck = format!(
            "detector
Vlo lo 0 {bias}
V1 a lo sin(0.7 5m 1meg) ac 1
R1 a b {resistance}
C1 b lo 100p
D1 b lo dm
.model dm d is=1e-14 rs=5
.end"
        );
        let mut args = vec!["--fund", "1meg", "--harmonics", k, "--json"];
        args.extend(flags);
        let table = json::sweep_table(&success(b.analysis(cmd, "detector.sp", &deck, &args)));
        let row = table["rows"]
            .array()
            .iter()
            .find(|r| r.array()[3].string().starts_with("r1"))
            .unwrap();
        // The mismatch draw has a standard deviation of one ohm.
        let i = if mismatch { 6 } else { 7 };
        [row.at(i), row.at(i + 1)]
    };
    let reference = run(0, "15", false);
    // Central difference of the plain HB Fourier coefficient at 100 +/- 0.1 ohm.
    close(reference[0], -8.2677e-8);
    close(reference[1], 2.245303e-6);
    for (bias, k) in [(5, "7"), (12, "15"), (48, "31")] {
        for mismatch in [false, true] {
            for (d, expected) in run(bias, k, mismatch).into_iter().zip(reference) {
                assert!((d / expected - 1.).abs() < 1e-7, "{bias} V, K={k}: {d}");
            }
        }
    }
}

#[test]
fn zero_bin_keeps_complex_derivative_and_repeated_rows_in_order() {
    let b = Bench::new();
    let run = |fmt| {
        success(
            b.analysis(
                "hb",
                "divider.sp",
                DIVIDER,
                &[
                    &["--sens", "v(out)", "--sens-harmonics", "0,1,0"][..],
                    if fmt == "json" {
                        &["--json"]
                    } else {
                        &["--format", "csv"]
                    },
                ]
                .concat(),
            ),
        )
    };
    let csv = run("csv");
    let rows: Vec<_> = csv
        .lines()
        .filter(|r| r.contains("\"vin.offset\""))
        .collect();
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[0], rows[2]);
    assert!(rows[1].starts_with("\"v(out)\",1,1000000,"));
    let fields: Vec<_> = rows[0].split(',').collect();
    assert_eq!(&fields[1..3], &["0", "0"]);
    close(fields[7].parse().unwrap(), 0.5);
    assert_eq!(&fields[9..], &["", ""]);
    assert_eq!(run("json").matches(",null,null]").count(), 10);
}

#[test]
fn cubic_second_harmonic_uses_the_full_probe_orbit_for_polar_resolution() {
    let b = Bench::new();
    // With x = Vin - bias, the cubic is odd. Its offset derivative contains
    // -0.3 sin²(wt), whose normalized second harmonic is +0.075.
    let run = |bias, scale, quadratic, harmonics, format| {
        let deck = format!(
            "cubic amplifier
Vin in 0 SIN({bias} 1 1meg)
Bamp out 0 V={scale}*({bias}+2*(v(in)-{bias})-0.1*(v(in)-{bias})^3+{quadratic}*(v(in)-{bias})^2)
.hb 1meg 5"
        );
        success(
            b.analysis(
                "hb",
                "cubic.sp",
                &deck,
                &[
                    &["--sens", "v(out)", "--sens-harmonics", harmonics][..],
                    if format == "json" {
                        &["--json"]
                    } else {
                        &["--format", "csv"]
                    },
                ]
                .concat(),
            ),
        )
    };
    for scale in [1., 1e-8] {
        for bias in [0, 1] {
            let csv = run(bias, scale, 0., "2", "csv");
            let row = csv.lines().find(|s| s.contains("\"vin.offset\"")).unwrap();
            let fields: Vec<_> = row.split(',').collect();
            close(fields[7].parse::<f64>().unwrap() / scale, 0.075);
            close(fields[8].parse::<f64>().unwrap() / scale, 0.);
            assert_eq!(&fields[9..], &["", ""]);
            let repeated = run(bias, scale, 0., "2,1,2", "csv");
            assert_eq!(repeated.lines().filter(|s| *s == row).count(), 2);
            let json = run(bias, scale, 0., "2", "json");
            assert!(
                json.contains(&format!("[{},null,null]", fields[..9].join(","))),
                "{json}"
            );
        }
        // This bin remains resolved even when its absolute amplitude falls below epsilon.
        let weak = run(1, scale, 1e-8, "2", "json");
        let table = json::sweep_table(&weak);
        let offset = table["rows"]
            .array()
            .iter()
            .find(|r| r.array()[3].string() == "vin.offset")
            .unwrap();
        close(offset.at(5) / scale, -2.5e-9);
        close(offset.at(7) / scale, 0.075);
        let expected_db = -0.075 / 2.5e-9 * 20. / std::f64::consts::LN_10;
        assert!((offset.at(9) / expected_db - 1.).abs() < 1e-6);
        assert!(offset.at(10).is_finite());
    }
}

#[test]
fn invalid_readouts_and_orders_fail_before_output() {
    let b = Bench::new();
    for (args, diagnostic) in [
        (vec!["--sens-harmonics", "1"], "requires driven"),
        (
            vec!["--sens", "v(out)", "--sens-harmonics", "0,,1"],
            "--sens-harmonics",
        ),
        (
            vec!["--sens", "v(out)", "--sens-harmonics", "-1"],
            "--sens-harmonics",
        ),
        (
            vec!["--sens", "v(out)", "--sens-harmonics", "4,7"],
            "--harmonics 7",
        ),
        (
            vec!["--sens", "v(out)", "--sens-harmonics", "32"],
            "--harmonics limit 31",
        ),
        (vec!["--sens", "i(missing)"], "missing"),
        (vec!["--sens", "v(out,in,0)"], "invalid measurement probe"),
        (vec!["--sens", "v(out)", "--pac", "1k"], "--sens"),
        (vec!["--sens", "v(out)", "--pnoise"], "single-tone"),
        (vec!["--sens", "v(out)", "--fund2", "1.1meg"], "single-tone"),
        (
            vec!["--sens", "vin", "--autonomous", "--sens-harmonics", "0"],
            "requires driven",
        ),
    ] {
        let out = b.analysis("hb", "divider.sp", DIVIDER, &args);
        assert!(!out.status.success() && out.stdout.is_empty(), "{args:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(diagnostic),
            "{out:?}"
        );
    }
}

#[test]
fn orbit_truncation_reports_a_higher_order() {
    let b = Bench::new();
    let deck = "pumped varactor
V1 in 0 SIN(-0.24 0.19 1meg)
R1 in out 470
D1 out 0 dm
.model dm D(IS=1e-16 CJO=2e-10 VJ=0.8 M=1)
.hb 1meg 1";
    let out = b.analysis("hb", "diode.sp", deck, &["--sens", "v(out)"]);
    assert!(!out.status.success() && out.stdout.is_empty());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("truncation at K=1") && err.contains("--harmonics 2"),
        "{err}"
    );
    success(b.analysis(
        "hb",
        "diode.sp",
        deck,
        &["--sens", "v(out)", "--harmonics", "6"],
    ));
}

#[test]
fn sg13g2_pa_with_varactor_gain_hd2_hd3_against_central_fd() {
    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && !bundle.exists() {
        eprintln!("SG13G2 model bundle unavailable");
        return;
    }
    let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/sp/hb_sensitivity.py");
    assert!(Command::new(super::PYTHON)
        .args(["-B", "-E", "-s"])
        .arg(script)
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(bundle)
        .status()
        .unwrap()
        .success());
}
