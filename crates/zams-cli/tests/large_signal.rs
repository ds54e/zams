#[path = "../../zams-solve/tests/support/json.rs"]
mod json;

use std::{
    path::Path,
    process::{Command, Output},
};

fn run(deck: &str, args: &[&str]) -> Output {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/sp")
        .join(deck);
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(["rf", "--netlist"])
        .arg(path)
        .args(["--f1", "1meg"])
        .args(args)
        .output()
        .unwrap()
}

#[test]
fn cubic_compression_and_equal_tone_intercepts_match_closed_form() {
    let out = run(
        "cubic.sp",
        &[
            "--rs",
            "40",
            "--rl",
            "80",
            "--ip3",
            "1.014142135623731meg",
            "--p1db",
        ],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = String::from_utf8(out.stdout).unwrap();
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("f1_hz,gain_db,input_p1db_dbm,output_p1db_dbm,f2_hz,iip3_dbm,oip3_dbm")
    );
    let data: Vec<f64> = lines
        .next()
        .unwrap()
        .split(',')
        .map(|x| x.parse().unwrap())
        .collect();
    // For input terminal peak x, the output peak is (4x - 9x³)/2.
    // The equal-tone IM3 peak is 9x³/2. Intersect it with the linear 2x.
    let ip3_peak_squared = 4. / 9.;
    let compression_ratio = 10f64.powf(-1. / 20.);
    let p1_peak_squared = ip3_peak_squared * (1. - compression_ratio);
    let dbm = |watts: f64| 10. * (1000. * watts).log10();
    for (measured, exact) in [
        (data[1], 10. * 2f64.log10()),
        (data[2], dbm(p1_peak_squared / 80.)),
        (
            data[3],
            dbm(4. * p1_peak_squared * compression_ratio.powi(2) / 160.),
        ),
        (data[5], dbm(ip3_peak_squared / 80.)),
        (data[6], dbm(4. * ip3_peak_squared / 160.)),
    ] {
        assert!(
            (measured - exact).abs() <= 0.1,
            "{measured} vs {exact}\n{text}"
        );
    }
}

#[test]
fn requires_explicit_terminations_and_a_compression_bracket() {
    for (options, error) in [
        (vec!["--p1db", "--rl", "80"], "--rs"),
        (vec!["--ip3", "1.1meg", "--rs", "40"], "--rl"),
        (vec!["--p1db", "--rs", "0", "--rl", "80"], "--rs"),
        (
            vec!["--ip3", "1meg", "--rs", "40", "--rl", "80"],
            "distinct",
        ),
        (
            vec!["--p1db", "--rs", "40", "--rl", "80", "--stop-dbm", "-48"],
            "bracket",
        ),
    ] {
        let out = run("cubic.sp", &options);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(error),
            "{out:?}"
        );
    }
}

#[test]
fn linear_tank_rejects_an_underresolved_carrier_and_has_no_cubic_intercept() {
    for (samples, error) in [
        ("20", "N and 2N"),
        ("512", "no resolved small-signal cubic"),
    ] {
        let out = run(
            "linear_tank.sp",
            &[
                "--rs",
                "40",
                "--rl",
                "80",
                "--ip3",
                "1.01meg",
                "--samples",
                samples,
                "--stop-dbm",
                "-47",
            ],
        );
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(error),
            "{out:?}"
        );
    }
}

#[test]
fn hb_compression_matches_the_cubic_gain_crossing_in_json() {
    let invoke = |workers| {
        run(
            "cubic.sp",
            &[
                "--engine",
                "hb",
                "--p1db",
                "--rs",
                "40",
                "--rl",
                "80",
                "--threads",
                workers,
                "--harmonics",
                "5",
                "--format",
                "json",
            ],
        )
    };
    let serial = invoke("1");
    assert!(
        serial.status.success(),
        "{}",
        String::from_utf8_lossy(&serial.stderr)
    );
    let parallel = invoke("20");
    assert!(parallel.status.success());
    assert_eq!(serial.stdout, parallel.stdout);
    let report = json::parse(std::str::from_utf8(&serial.stdout).unwrap());
    assert_eq!(report["columns"].array()[2].string(), "input_p1db_dbm");
    assert_eq!(report["columns"].array()[3].string(), "output_p1db_dbm");
    let data = &report["rows"].array()[0];
    let input = 10. * (1000. / 80. * 4. / 9. * (1. - 10_f64.powf(-0.05))).log10();
    assert!((data.at(2) - input).abs() < 0.02);
    assert!((data.at(3) - (input + 10. * 2_f64.log10() - 1.)).abs() < 0.02);
}

#[test]
fn hb_ip3_matches_shooting_and_preserves_the_combined_report() {
    let options = ["--p1db", "--ip3", "1.25meg", "--rs", "40", "--rl", "80"];
    let invoke = |engine, threads| {
        let mut args = options.to_vec();
        args.extend(["--engine", engine, "--threads", threads]);
        let out = run("cubic.sp", &args);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    };
    let hb = invoke("hb", "1");
    assert_eq!(hb, invoke("hb", "20"));
    let shooting = invoke("shooting", "1");
    assert_eq!(hb.lines().next(), shooting.lines().next());
    let row = |s: &str| {
        s.lines()
            .nth(1)
            .unwrap()
            .split(',')
            .map(|v| v.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let (hb, shooting) = (row(&hb), row(&shooting));
    let iip3 = 10. * (1000.0_f64 * 4. / (9. * 80.)).log10();
    for (i, expected) in [(5, iip3), (6, iip3 + 10. * 2_f64.log10())] {
        assert!((hb[i] - expected).abs() <= 0.15, "{} vs {expected}", hb[i]);
        assert!((hb[i] - shooting[i]).abs() <= 0.2);
    }
}

#[test]
fn hb_ip3_requires_a_resolved_nonoverlapping_mixing_product() {
    for (deck, f2, k, diagnostic) in [
        ("cubic.sp", "1.25meg", "1", "sideband -2"),
        ("cubic.sp", "1.5meg", "5", "alias"),
        (
            "linear_tank.sp",
            "1.25meg",
            "5",
            "no resolved small-signal cubic",
        ),
    ] {
        let out = run(
            deck,
            &[
                "--engine",
                "hb",
                "--ip3",
                f2,
                "--rs",
                "40",
                "--rl",
                "80",
                "--harmonics",
                k,
                "--stop-dbm",
                "-47",
            ],
        );
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(diagnostic),
            "{out:?}"
        );
    }
}
