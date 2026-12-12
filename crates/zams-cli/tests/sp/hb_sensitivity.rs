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
            let mut flags = vec!["--sens", probe, "--format", "json"];
            flags.extend(extra);
            success(b.analysis("hb", "divider.sp", DIVIDER, &flags))
        };
        let output = run(&[]);
        assert_eq!(output, run(&["--sens-harmonics", "1"]));
        let table = json::parse(&output);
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
fn zero_bin_keeps_complex_derivative_and_repeated_rows_in_order() {
    let b = Bench::new();
    let run = |fmt| {
        success(b.analysis(
            "hb",
            "divider.sp",
            DIVIDER,
            &[
                "--sens",
                "v(out)",
                "--sens-harmonics",
                "0,1,0",
                "--format",
                fmt,
            ],
        ))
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
    assert!(Command::new("python3")
        .args(["-B", "-E", "-s"])
        .arg(script)
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(bundle)
        .status()
        .unwrap()
        .success());
}
