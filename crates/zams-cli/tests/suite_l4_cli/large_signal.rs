#[allow(unused_imports)]
use crate::json;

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
fn shooting_compression_converges_with_an_inductive_emitter_lead() {
    let deck = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/sp/emitter_lead.sp");
    for samples in ["128", "256"] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["rf", "--netlist"])
            .arg(&deck)
            .args([
                "--f1",
                "100meg",
                "--rs",
                "50",
                "--rl",
                "75",
                "--p1db",
                "--start-dbm",
                "-60",
                "--samples",
                samples,
                "--json",
            ])
            .output()
            .unwrap();
        assert!(out.status.success(), "{samples} samples: {out:?}");
        let report = crate::table(std::str::from_utf8(&out.stdout).unwrap());
        let dbm = report["rows"].array()[0].at(3);
        // The 512-sample reference with explicit abstol=1e-13 is 18.57777 dBm.
        assert!((dbm - 18.57777).abs() < 0.001, "{samples} samples: {dbm}");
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
        // At exactly 20 the source's period/20 cap forces subdivision.
        ("20", "solver subdivided the 20-step RF mesh"),
        ("21", "N and 2N"),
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
                "--json",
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
    assert_eq!(
        std::str::from_utf8(&serial.stdout).unwrap(),
        crate::result::serial_provenance(std::str::from_utf8(&parallel.stdout).unwrap())
    );
    let report = crate::table(std::str::from_utf8(&serial.stdout).unwrap());
    assert_eq!(
        report["columns"].array()[2]["name"].string(),
        "input_p1db_dbm"
    );
    assert_eq!(
        report["columns"].array()[3]["name"].string(),
        "output_p1db_dbm"
    );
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

#[test]
fn qphb_equal_tones_and_fixed_wanted_compression() {
    let options = [
        "--engine",
        "qphb",
        "--rs",
        "40",
        "--rl",
        "80",
        "--ip3",
        "1.025meg",
        "--blocker",
        "--wanted-dbm",
        "-50",
        "--start-dbm",
        "-36",
        "--stop-dbm",
        "-12",
        "--step-db",
        "6",
    ];
    let invoke = |threads| {
        let out = run(
            "cubic.sp",
            &[&options[..], &["--threads", threads]].concat(),
        );
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let csv = invoke("1");
    assert_eq!(csv, invoke("20"));
    let header: Vec<_> = csv.lines().next().unwrap().split(',').collect();
    let rows: Vec<_> = csv
        .lines()
        .skip(1)
        .map(|l| l.split(',').collect::<Vec<_>>())
        .collect();
    assert_eq!(rows.len(), 5);
    let read = |row: usize, key| rows[row][header.iter().position(|s| *s == key).unwrap()];
    assert!(read(0, "iip3_dbm").is_empty());
    assert!(read(4, "im5_lower_dbm").is_empty() && read(4, "im5_upper_dbm").is_empty());
    let number = |i, k| read(i, k).parse::<f64>().unwrap();
    let iip3 = 10. * (1000_f64 * 4. / (9. * 80.)).log10();
    for k in ["iip3_dbm", "iip3_upper_dbm"] {
        assert!((number(1, k) - iip3).abs() < 0.01);
    }
    // The matched input voltage has peak squared 2 Rs Pav. Multiplication
    // of wanted and blocker sinusoids in the cubic produces 18*x_block²
    // of gain loss before the output divider.
    let x2 = |dbm: f64| 80e-3 * 10_f64.powf(dbm / 10.);
    let base = 4. - 9. * x2(-50.);
    let loss = 20. * (base / (base - 18. * x2(-12.))).log10();
    assert!((number(4, "blocker_compression_db") - loss).abs() < 1e-8);
}

#[test]
fn qphb_rejects_unresolved_products_and_conflicting_drives() {
    for (deck, flags, error) in [
        ("linear_tank.sp", &["--ip3", "1.025meg"][..], "no resolved"),
        (
            "cubic.sp",
            &["--ip3", "1.025meg", "--harmonics", "3"],
            "IM5",
        ),
        (
            "cubic.sp",
            &["--ip3", "1.025meg", "--blocker", "1.03meg"],
            "same F2",
        ),
        (
            "cubic.sp",
            &["--ip3", "1.025meg", "--harmonics", "3,2"],
            "IM5",
        ),
        ("cubic.sp", &["--blocker"], "requires F2"),
    ] {
        let args = [
            &[
                "--engine",
                "qphb",
                "--rs",
                "40",
                "--rl",
                "80",
                "--start-dbm",
                "-40",
                "--stop-dbm",
                "-37",
            ][..],
            flags,
        ]
        .concat();
        let out = run(deck, &args);
        assert!(
            !out.status.success()
                && out.stdout.is_empty()
                && String::from_utf8_lossy(&out.stderr).contains(error),
            "{out:?}"
        );
    }
}

fn load_pull_oracle(script: &str, bundle: Option<&Path>) {
    let mut cmd = Command::new(if cfg!(windows) { "python" } else { "python3" });
    cmd.arg("-B")
        .arg(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/large_signal")
                .join(script),
        )
        .arg(env!("CARGO_BIN_EXE_zams"));
    if let Some(bundle) = bundle {
        cmd.arg(bundle);
    }
    assert!(cmd.status().unwrap().success(), "{script}");
}

#[test]
fn load_pull_thevenin_and_class_f_contours() {
    load_pull_oracle("load_pull_contours.py", None);
}

#[test]
fn load_pull_psp103_common_source_vs_ngspice47() {
    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && !bundle.exists() {
        return;
    }
    load_pull_oracle("load_pull_psp103.py", Some(&bundle));
}

#[test]
fn load_pull_rejects_invalid_modes_and_terminations() {
    for (args, message) in [
        (vec!["--load-pull"], "--engine hb"),
        (
            vec!["--engine", "hb", "--gamma", "0"],
            "require --load-pull",
        ),
        (
            vec!["--engine", "hb", "--load-pull", "--p1db"],
            "incompatible",
        ),
        (
            vec!["--engine", "hb", "--load-pull", "0;0.9+0.5j"],
            "unit disk",
        ),
        // The rounded magnitude is one, but the exact squared norm exceeds one.
        (
            vec![
                "--engine",
                "hb",
                "--load-pull",
                "--gamma",
                "0.9999999999999999,1.4901161193847656e-8",
            ],
            "unit disk",
        ),
        (
            vec!["--engine", "hb", "--load-pull", "--gamma", "NaN"],
            "finite",
        ),
        (
            vec!["--engine", "hb", "--load-pull", "1", "--gamma", "0"],
            "once",
        ),
        (
            vec!["--engine", "hb", "--load-pull", "--harmonic-loads", "1:-1"],
            "outside",
        ),
        (
            vec![
                "--engine",
                "hb",
                "--load-pull",
                "--harmonic-loads",
                "2:0;2:1",
            ],
            "duplicate load",
        ),
        (
            vec!["--engine", "hb", "--load-pull", "--stop-dbm", "-5"],
            "incompatible",
        ),
    ] {
        let out = run("cubic.sp", &args);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(message),
            "{out:?}"
        );
    }
}

fn hot_s_oracle(device: &str) {
    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && !bundle.exists() {
        return;
    }
    let status = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/large_signal/hot_s_ngspice.py"
        ))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(bundle)
        .arg(device)
        .status()
        .unwrap();
    assert!(status.success(), "{device}");
}

#[test]
fn hot_s_psp103_common_source_vs_ngspice47() {
    hot_s_oracle("psp103");
}

#[test]
fn hot_s_npn13g2_common_emitter_vs_ngspice47() {
    hot_s_oracle("vbic_1p3");
}

#[test]
fn hot_s_cubic_amplifier_matches_closed_form_and_load_pull() {
    let invoke = |options: &[&str]| {
        let args = [&["--engine", "hb", "--pin-dbm", "-10"][..], options].concat();
        let out = run("cubic.sp", &args);
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let hot = crate::table(&invoke(&[
        "--hot-s",
        "--predict-gamma",
        "0.3,-0.2",
        "--json",
    ]));
    let read = |row: usize, column| {
        let i = hot["columns"]
            .array()
            .iter()
            .position(|c| c["name"].string() == column)
            .unwrap();
        hot["rows"].array()[row].at(i)
    };
    let load = invoke(&["--load-pull", "0.3,-0.2"]);
    let mut lines = load.lines();
    let i = lines
        .next()
        .unwrap()
        .split(',')
        .position(|c| c == "p_out_w")
        .unwrap();
    let loaded_power: f64 = lines
        .next()
        .unwrap()
        .split(',')
        .nth(i)
        .unwrap()
        .parse()
        .unwrap();
    assert_eq!(hot["rows"].array().len(), 2);
    assert_eq!(read(0, "phase_deg"), 0.);
    assert_eq!(read(1, "phase_deg"), 90.);
    // V(in)[1] = scale*a1 and b2 = gain*(4x - 36x|x|²), with a sine pump.
    let scale = 34_f64.sqrt() * 40. / 57.;
    let gain = (2_f64 / 19.).sqrt() * 19. / 99.;
    let x2 = scale.powi(2) * 1e-4;
    let reflection = (80. - 19.) / 99.;
    for (column, expected) in [
        ("s21_re", gain * scale * (4. - 72. * x2)),
        ("t21_re", gain * scale * 36. * x2),
        ("s22_re", reflection),
        ("t22_re", 0.),
        ("hot_s22_re", reflection),
        ("p_out_hb_w", loaded_power),
        ("p_out_pred_w", loaded_power),
    ] {
        let actual = read(0, column);
        assert!(
            (actual - expected).abs() < 1e-10,
            "{column}: {actual} vs {expected}"
        );
    }
}

#[test]
fn hot_s_rejects_invalid_options_before_emitting_rows() {
    for (options, message) in [
        (&["--hot-s"][..], "--engine hb"),
        (&["--engine", "hb", "--hot-s"], "--pin-dbm"),
        (&["--engine", "hb", "--hot-s", "--p1db"], "incompatible"),
        (
            &["--engine", "hb", "--hot-s", "--load-pull"],
            "incompatible",
        ),
        (
            &["--engine", "hb", "--predict-gamma", "0.1"],
            "require --hot-s",
        ),
        (
            &[
                "--engine",
                "hb",
                "--hot-s",
                "--pin-dbm",
                "-5",
                "--phase-deg",
                "0,NaN",
            ],
            "finite",
        ),
        (
            &[
                "--engine",
                "hb",
                "--hot-s",
                "--pin-dbm",
                "-5",
                "--predict-gamma",
                "1.1",
            ],
            "unit disk",
        ),
    ] {
        let out = run("cubic.sp", options);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(message),
            "{out:?}"
        );
    }
}

#[test]
fn envelope_psp103_and_high_q_vs_ngspice47() {
    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && !bundle.exists() {
        return;
    }
    load_pull_oracle("envelope_ngspice.py", Some(&bundle));
}

#[test]
fn adaptive_envelope_psp103_burst_vs_ngspice47() {
    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && !bundle.exists() {
        return;
    }
    load_pull_oracle("adaptive_envelope.py", Some(&bundle));
}

fn envelope_cli(command: &str, flags: &[&str]) -> Output {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.arg(command);
    if command == "rf" {
        cmd.args(["--engine", "envlp"]);
    } else {
        cmd.arg("--envelope");
    }
    cmd.args([
        "--netlist",
        concat!(env!("CARGO_MANIFEST_DIR"), "/tests/sp/envelope.sp"),
        "--dtau",
        "2u",
        "--probe",
        "v(src,ref)",
    ]);
    crate::full_report(cmd.args(flags))
}

#[test]
fn envelope_aliases_preserve_carrier_reference_bias_and_signed_iq() {
    for (args, iq) in [
        (
            vec!["--am", "0.5,125k", "--points", "5"],
            vec![(1., 0.), (1.5, 0.), (1., 0.), (0.5, 0.), (1., 0.)],
        ),
        (
            vec!["--iq", "0,1;-1,0;0,-0.75;0.2,0.6"],
            vec![(0., 1.), (-1., 0.), (0., -0.75), (0.2, 0.6)],
        ),
    ] {
        let serial = envelope_cli("hb", &[args.as_slice(), &["--threads", "1"]].concat());
        assert!(serial.status.success(), "{serial:?}");
        let parallel = envelope_cli("rf", &[args.as_slice(), &["--threads", "20"]].concat());
        assert!(parallel.status.success(), "{parallel:?}");
        assert_eq!(
            std::str::from_utf8(&serial.stdout).unwrap(),
            crate::result::serial_provenance(
                &std::str::from_utf8(&parallel.stdout)
                    .unwrap()
                    .replace(r#""command":"rf""#, r#""command":"hb""#)
                    .replace(r#""analysis":"rf""#, r#""analysis":"hb""#)
            )
        );
        let report = crate::table(std::str::from_utf8(&serial.stdout).unwrap());
        let rows = report["rows"].array();
        assert_eq!(rows.len(), 3 * iq.len());
        let (s, c) = 30_f64.to_radians().sin_cos();
        for (n, (i, q)) in iq.into_iter().enumerate() {
            let dc = &rows[3 * n];
            let fund = &rows[3 * n + 1];
            assert!((dc.at(6) - 0.4).abs() < 1e-12);
            assert!((fund.at(0) - 2e-6 * n as f64).abs() < 1e-18);
            assert!((fund.at(6) - 0.2 * (s * i + c * q)).abs() < 1e-12);
            assert!((fund.at(7) - 0.2 * (s * q - c * i)).abs() < 1e-12);
            assert!(rows[3 * n + 2].at(8) < 1e-12);
        }
    }
}

#[test]
fn envelope_rejects_ambiguous_or_unresolved_modulation() {
    for (args, diagnostic) in [
        (vec!["--iq", "1,0;1,NaN"], "non-finite"),
        (vec!["--iq", "0,1", "--points", "2"], "match"),
        (vec!["--am", "0.5,250k", "--points", "2"], "Nyquist"),
        (vec!["--pulse", "0,1u,2u,4u,5u", "--points", "10"], "timing"),
        (vec!["--iq", "1,0", "--am", "0.5,1k"], "exactly one"),
        (vec!["--iq", "0,0", "--pac"], "unknown option"),
    ] {
        let out = envelope_cli("hb", &args);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(diagnostic),
            "{out:?}"
        );
    }
}

#[test]
fn envelope_file_limits_and_staged_sweep_output() {
    load_pull_oracle("envelope_io.py", None);
}

#[test]
fn adaptive_envelope_visits_pwl_corners_and_holds_endpoint_gains() {
    let args = [
        "--adaptive",
        "--stop",
        "41u",
        "--max-step",
        "8u",
        "--pwl",
        "5u,-1;17u,2;26u,0.5",
    ];
    let out = envelope_cli("rf", &args);
    assert!(out.status.success(), "{out:?}");
    let report = crate::table(std::str::from_utf8(&out.stdout).unwrap());
    let rows = report["rows"].array();
    let mut times = vec![];
    let (frames, remainder) = rows.as_chunks::<3>();
    assert!(remainder.is_empty());
    for frame in frames {
        let (t, gain) = (frame[1].at(0), frame[1].at(1));
        times.push(t);
        let expected = -1. + 3. * ((t - 5e-6) / 12e-6).clamp(0., 1.)
            - 1.5 * ((t - 17e-6) / 9e-6).clamp(0., 1.);
        assert!((gain - expected).abs() < 1e-12);
        assert!((frame[0].at(6) - 0.4).abs() < 1e-12);
        assert!((frame[1].at(6) - 0.1 * gain).abs() < 1e-12);
        assert!((frame[1].at(7) + 0.2 * 30_f64.to_radians().cos() * gain).abs() < 1e-12);
    }
    for t in [0., 5e-6, 17e-6, 26e-6, 41e-6] {
        assert!(times.contains(&t), "{times:?}");
    }
}

#[test]
fn adaptive_envelope_defaults_resolve_rc_edges() {
    let dir = crate::test_dir::create("rc-envelope");
    let run_rc = |r, modulation, gain, extra: &[&str]| {
        std::fs::write(
            dir.join("rc.sp"),
            format!("RC low-pass\nV1 in 0 SIN(0 1 1meg)\nR1 in a {r}\nC1 a 0 100p\n.end\n"),
        )
        .unwrap();
        crate::full_report(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&dir)
                .args([
                    "rf",
                    "--engine",
                    "envlp",
                    "--netlist",
                    "rc.sp",
                    "--fund",
                    "1meg",
                    "--harmonics",
                    "3",
                    "--probe",
                    "v(a)",
                    "--adaptive",
                    "--stop",
                    "60u",
                    modulation,
                    gain,
                ])
                .args(extra),
        )
    };
    let pulse = "10u,1u,1u,20u,60u";
    for (r, modulation, gain, plateau, amplitude) in [
        (50., "--pulse", pulse, 31e-6, 1.),
        (1000., "--pwl", "0,1;10u,1;30u,2;60u,2", 60e-6, 2.),
    ] {
        let out = run_rc(r, modulation, gain, &[]);
        assert!(out.status.success(), "{out:?}");
        let report = crate::table(std::str::from_utf8(&out.stdout).unwrap());
        let rows = report["rows"].array();
        assert_eq!(rows.last().unwrap().at(0), 60e-6);
        let point = rows
            .iter()
            .find(|row| row.at(0) == plateau && row.at(4) == 1.)
            .unwrap();
        let expected = amplitude / 1_f64.hypot(std::f64::consts::TAU * 1e6 * r * 100e-12);
        assert!((point.at(8) - expected).abs() < 1e-6);
    }
    let limited = run_rc(50., "--pulse", pulse, &["--min-step", "1n"]);
    assert!(!limited.status.success());
    let error = String::from_utf8(limited.stderr).unwrap();
    assert!(
        error.contains("--min-step") && error.contains("--atol"),
        "{error}"
    );
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn adaptive_envelope_rejects_bad_controls_and_knots() {
    for (flags, message) in [
        (vec!["--pwl", "1u,1;1u,0"], "strictly increasing"),
        (vec!["--pwl", "-1u,1;0,2"], "nonnegative"),
        (vec!["--pwl", "0,NaN"], "non-finite"),
        (vec!["--pwl", "0,1", "--iq", "0,1"], "uniform samples"),
        (vec!["--am", "0.5,250k", "--max-step", "4u"], "Nyquist"),
        (
            vec!["--pulse", "0,1u,1u,1u,4u", "--points", "5"],
            "uniform samples",
        ),
        (vec!["--pwl", "0,1", "--atol", "0"], "tolerances"),
        (vec!["--pwl", "0,1", "--min-step", "3u"], "step bounds"),
    ] {
        let out = envelope_cli(
            "rf",
            &[&["--adaptive", "--stop", "12u"], &flags[..]].concat(),
        );
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(message),
            "{out:?}"
        );
    }
}

#[test]
fn envelope_cubic_port_mixer_keeps_cross_quadrature_terms() {
    // The matched input halves the open-circuit drive. The matched output
    // halves 4*v - 12*v^3. Its peak fundamental is (2 - 4.5*|V|^2)*V.
    for modulation in [
        vec!["--iq", "0.3,0.8;-0.9,0.6;0.2,-1;0,0"],
        vec!["--am", "0.9,125k", "--points", "4"],
    ] {
        let mut args = vec![
            "--engine",
            "envlp",
            "--pin-dbm",
            "-5",
            "--rs",
            "40",
            "--rl",
            "80",
            "--harmonics",
            "3",
            "--dtau",
            "2u",
            "--json",
        ];
        args.extend(modulation);
        let out = run("cubic.sp", &args);
        assert!(out.status.success(), "{out:?}");
        let report = crate::table(std::str::from_utf8(&out.stdout).unwrap());
        let rows = report["rows"].array();
        assert_eq!(rows.len(), 16);
        let input = 0.5 * (8. * 40. * 1e-3 * 10f64.powf(-0.5)).sqrt();
        for frame in rows.as_chunks::<4>().0 {
            let fund = &frame[1];
            let v = zams_solve::Complex64::new(fund.at(2), -fund.at(1)) * input;
            let third = v * v * v * (-1.5);
            let exact = v * (2. - 4.5 * v.abs().powi(2));
            for (row, z) in [(fund, exact), (&frame[3], third)] {
                assert!((row.at(6) - z.re).abs() < 1e-10);
                assert!((row.at(7) - z.im).abs() < 1e-10);
            }
        }
    }
}

fn cubic_metrics(iq: &str, flags: &[&str]) -> Output {
    let args = [
        "--engine",
        "envlp",
        "--pin-dbm",
        "-5",
        "--rs",
        "40",
        "--rl",
        "80",
        "--harmonics",
        "3",
        "--dtau",
        "2u",
        "--iq",
        iq,
    ];
    run("cubic.sp", &[&args[..], flags].concat())
}

// Two tones at bins +/-2 of 16. The cubic adds IM3 at bins +/-6.
fn two_tone() -> Vec<f64> {
    (0..16)
        .map(|n| (std::f64::consts::TAU * n as f64 / 8. + 0.3).cos())
        .collect()
}

fn iq_rows(x: &[f64]) -> String {
    let rows: Vec<_> = x.iter().map(|x| format!("{x},0")).collect();
    rows.join(";")
}

const CHANNEL: [&str; 2] = ["--channel", "156250,156250"];

#[test]
fn envelope_am_acpr_splits_even_channel_edges() {
    let deck = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/fixtures/issues/1336/pa.sp"
    );
    let drive = [
        "--engine",
        "envlp",
        "--harmonics",
        "5",
        "--dtau",
        "4u",
        "--points",
        "64",
    ];
    let am = [
        "--am",
        "0.5,7812.5",
        "--probe",
        "v(out)",
        "--report",
        "summary",
        "--json",
    ];
    // Expanding 2x - 0.225x³ at x = 1 + 0.5 sin(t) gives the following
    // two-sided magnitudes at bins 0, 2, 4 and 6. Only bin 4 is on an edge.
    let [dc, a, b, c] = [1.690625_f64, 0.320703125, 0.0421875, 0.003515625];
    for (channel, weight, exit) in [("27343.75,31250", 0., 0), ("31250,31250", 0.5, 1)] {
        let limits = ["--channel", channel, "--max-acpr", "-50"];
        let out = run(deck, &[&drive[..], &am, &limits].concat());
        assert_eq!(out.status.code(), Some(exit), "{out:?}");
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let metrics = &doc["summary"]["envelope_metrics"].array()[0];
        let main = dc * dc + 2. * (a * a + weight * b * b);
        let expected = 10. * ((c * c + weight * b * b) / main).log10();
        for key in ["acpr_lower_dbc", "acpr_upper_dbc", "acpr_worst_dbc"] {
            assert!(
                (metrics[key].number() - expected).abs() < 1e-8,
                "{key} {metrics:?}"
            );
        }
    }
}

#[test]
fn envelope_metrics_match_cubic_closed_form() {
    let x = two_tone();
    let a = 0.5 * (8. * 40. * 1e-3 * 10f64.powf(-0.5)).sqrt();
    // The mixer test above derives this peak fundamental.
    let y: Vec<_> = x
        .iter()
        .map(|x| a * x * (2. - 4.5 * (a * x).powi(2)))
        .collect();
    let dot = |u: &[f64], v: &[f64]| u.iter().zip(v).map(|(u, v)| u * v).sum::<f64>();
    let rho2 = dot(&x, &y).powi(2) / (dot(&x, &x) * dot(&y, &y));
    let gains: Vec<_> = x
        .iter()
        .zip(&y)
        .map(|(x, y)| 20. * (y / x).log10())
        .collect();
    let fund = a * (2. - 4.5 * 0.75 * a * a) / 2.;
    let im3 = 4.5 * a.powi(3) / 8.;
    let acpr = 10. * (im3 * im3 / (2. * fund * fund)).log10();
    let expected = [
        ("evm_rms_percent", 100. * ((1. - rho2) / rho2).sqrt()),
        ("gain", dot(&x, &y) / dot(&x, &x)),
        ("gain_phase_deg", 0.),
        (
            "am_am_db",
            gains.iter().copied().fold(f64::MIN, f64::max)
                - gains.iter().copied().fold(f64::MAX, f64::min),
        ),
        ("am_pm_deg", 0.),
        ("acpr_lower_dbc", acpr),
        ("acpr_upper_dbc", acpr),
        ("acpr_worst_dbc", acpr),
        ("obw_uncertainty_hz", 31250.),
    ];
    let args = [&CHANNEL[..], &["--report", "summary", "--json"]].concat();
    let out = cubic_metrics(&iq_rows(&x), &args);
    assert!(out.status.success(), "{out:?}");
    let report = crate::table(std::str::from_utf8(&out.stdout).unwrap());
    let rows = report["rows"].array();
    assert_eq!(rows.len(), 1);
    let csv = cubic_metrics(&iq_rows(&x), &args[..4]);
    let csv = String::from_utf8(csv.stdout).unwrap();
    let names: Vec<_> = csv.lines().next().unwrap().split(',').collect();
    assert_eq!(csv.lines().count(), 2);
    for (name, value) in expected {
        let i = names.iter().position(|n| *n == name).unwrap();
        assert!((rows[0].at(i) - value).abs() < 1e-6, "{name} {value} {csv}");
    }

    // Prepended samples and the drive-off samples do not enter the curve.
    let padded = [&[0., 0.7][..], &x, &[0.]].concat();
    let out = cubic_metrics(&iq_rows(&padded), &["--skip", "2", "--report", "am"]);
    assert!(out.status.success(), "{out:?}");
    let csv = String::from_utf8(out.stdout).unwrap();
    let mut lines = csv.lines();
    assert_eq!(
        lines.next(),
        Some("time_s,probe,input,output,gain,phase_deg")
    );
    for (n, (x, y)) in x.iter().zip(&y).enumerate() {
        let row: Vec<_> = lines.next().unwrap().rsplitn(5, ',').collect();
        let at = |i: usize| row[i].parse::<f64>().unwrap();
        assert!((at(3) - x.abs()).abs() < 1e-12);
        assert!((at(2) - y.abs()).abs() < 1e-9);
        assert!((at(1) - y / x).abs() < 1e-7);
        assert!(at(0).abs() < 1e-6);
        let time: f64 = csv
            .lines()
            .nth(n + 1)
            .unwrap()
            .split(',')
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!((time - 2e-6 * (n + 2) as f64).abs() < 1e-15);
    }
    assert_eq!(lines.next(), None);
}

#[test]
fn envelope_metric_limits_set_checks_and_exit_status() {
    let iq = iq_rows(&two_tone());
    let plain = cubic_metrics(&iq, &[]);
    assert!(plain.status.success(), "{plain:?}");
    for (evm, acpr, code) in [("5", "-20", 0), ("0.1", "-20", 1), ("5", "-90", 1)] {
        let limits = [&CHANNEL[..], &["--max-evm", evm, "--max-acpr", acpr]].concat();
        // Limits alone retain the envelope table.
        let out = cubic_metrics(&iq, &limits);
        assert_eq!(out.status.code(), Some(code), "{out:?}");
        assert_eq!(out.stdout, plain.stdout);
        let out = cubic_metrics(&iq, &[&limits[..], &["--json"]].concat());
        assert_eq!(out.status.code(), Some(code), "{out:?}");
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(report["schema"].string(), "zams.result/3");
        assert_eq!(
            report["status"].string(),
            if code == 0 { "PASS" } else { "FAIL" }
        );
        let metrics = &report["summary"]["envelope_metrics"].array()[0];
        let checks = report["checks"].array();
        assert_eq!(checks.len(), 2);
        for check in checks {
            let name = check["name"].string();
            let value = check["value"].number();
            assert_eq!(value, metrics[name].number());
            let status = if value > check["max"].number() {
                "FAIL"
            } else {
                "PASS"
            };
            assert_eq!(check["status"].string(), status, "{name}");
        }
    }
}

#[test]
fn envelope_metrics_reject_unusable_records_before_output() {
    let off_grid = ["--channel", "100k,200k"];
    let wide = ["--channel", "156250,250k"];
    for (iq, flags, message) in [
        ("1,0;0,1", &["--report", "wide"][..], "full, summary or am"),
        ("1,0;0,1", &["--max-acpr", "-30"], "--channel"),
        ("1,0;0,1", &["--max-evm", "-1"], "nonnegative"),
        ("1,0;0,1", &["--max-evm", "NaN"], "non-finite"),
        (
            "1,0;0,1",
            &["--report", "summary", "--skip", "1"],
            "two samples",
        ),
        ("1,0;0,1;1,1", &["--channel", "1,1"], "bin width"),
        (&iq_rows(&two_tone()), &off_grid, "31250 Hz bin width"),
        (&iq_rows(&two_tone()), &wide, "adjacent channels"),
        (
            "1,0;0,1;1,1;1,0;0,1",
            &["--channel", "100k,100k"],
            "power of two",
        ),
        ("0,0;0,0", &["--report", "summary"], "drive gain is zero"),
        ("0,0;1,0", &["--report", "am"], "two nonzero"),
    ] {
        let out = cubic_metrics(iq, flags);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(message),
            "{message}: {out:?}"
        );
    }
    let args = [
        "--adaptive",
        "--stop",
        "12u",
        "--pwl",
        "0,1",
        "--report",
        "summary",
    ];
    let out = envelope_cli("hb", &args);
    assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stderr).contains("uniform samples"));
}

#[test]
fn envelope_metric_flag_errors_are_usage_errors() {
    let iq = iq_rows(&two_tone());
    for (flags, code) in [
        (&["--report", "wide"][..], 2),
        (&["--max-acpr", "-30"], 2),
        (&["--channel", "156250"], 2),
        (&["--channel", "0,1"], 2),
        (&["--channel", "2,1"], 2),
        (&["--max-evm", "-1"], 2),
        (&["--skip", "x"], 2),
        // The record, not the flags, rejects an off-grid channel.
        (&["--channel", "100k,200k"], 3),
    ] {
        let out = cubic_metrics(&iq, flags);
        assert_eq!(out.status.code(), Some(code), "{flags:?} {out:?}");
        assert!(out.stdout.is_empty(), "{out:?}");
    }
    let args = [
        "--adaptive",
        "--stop",
        "12u",
        "--pwl",
        "0,1",
        "--max-evm",
        "5",
    ];
    let out = envelope_cli("hb", &args);
    assert_eq!(out.status.code(), Some(2), "{out:?}");
    // The metric conflict takes precedence over the invalid adaptive mesh.
    let out = envelope_cli("hb", &["--adaptive", "--iq", "1,0;0,1", "--max-evm", "5"]);
    assert_eq!(out.status.code(), Some(2), "{out:?}");
    assert!(out.stdout.is_empty(), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stderr).contains("uniform samples"));
}

#[test]
fn envelope_iq_rejects_a_seventeenth_harmonic_aliased_to_dc() {
    // K=1 has 17 Newton phases. T17(cos(theta)) is one at every one.
    let out = run(
        "envelope-alias.sp",
        &[
            "--engine", "envlp", "--dtau", "2u", "--iq", "0,0;0,1", "--probe", "v(out)",
        ],
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
    assert!(
        err.contains("step 1") && err.contains("harmonic truncation") && err.contains("residual"),
        "{err}"
    );
}

#[test]
fn envelope_iq_scales_biased_sin_coefficients_before_adding_dc() {
    let out = run(
        "envelope-tiny.sp",
        &[
            "--engine",
            "envlp",
            "--dtau",
            "2u",
            "--iq",
            "0,0;0,1e15",
            "--probe",
            "v(out)",
            "--json",
        ],
    );
    assert!(out.status.success(), "{out:?}");
    let report = crate::table(std::str::from_utf8(&out.stdout).unwrap());
    let rows = report["rows"].array();
    assert_eq!(rows.len(), 4);
    assert!((rows[2].at(6) - 2.).abs() < 1e-12);
    assert!((rows[3].at(6) - 0.01).abs() < 1e-12);
    assert!((rows[3].at(7) - 0.02).abs() < 1e-12);
}

#[test]
fn envelope_iq_rejects_pulses_at_the_negative_peak_and_between_thresholds() {
    for deck in ["envelope-peak.sp", "envelope-window.sp"] {
        let out = run(
            deck,
            &[
                "--engine", "envlp", "--dtau", "2u", "--iq", "0,0;0,1", "--probe", "v(out)",
            ],
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            err.contains("step 1") && err.contains("harmonic truncation"),
            "{err}"
        );
    }
}

#[test]
fn envelope_iq_detects_the_floor_pulse_residual() {
    for workers in ["1", "20"] {
        let args = [
            "--engine", "envlp", "--dtau", "2u", "--iq", "0,0;0,1", "--probe", "v(out)",
        ];
        let out = run(
            "envelope-floor.sp",
            &[&args[..], &["--threads", workers]].concat(),
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            err.contains("step 1")
                && err.contains("harmonic truncation")
                && err.contains("residual"),
            "{err}"
        );
    }
}

#[test]
fn shooting_ip3_rejects_overlapping_pac_sidebands() {
    for f2 in ["500k", "1.5meg", "1.5000000000000002meg", "2.5meg", "3meg"] {
        let out = run(
            "cubic.sp",
            &[
                "--engine", "shooting", "--ip3", f2, "--rs", "40", "--rl", "80",
            ],
        );
        assert!(!out.status.success() && out.stdout.is_empty(), "{f2}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("alias"),
            "{out:?}"
        );
    }
}

#[test]
fn hb_drive_overrides_cannot_certify_deck_amplitude_assertions() {
    let dir = crate::test_dir::create("hb-assert");
    let deck = "divider
V1 in 0 SIN(0 1 1meg)
R1 in out 1k
R2 out 0 9k
.assert v(out) 1.0
.tran 10n 4u
.end";
    let run = |cmd, flags: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([
                cmd,
                "d.sp",
                "--fund",
                "1meg",
                "--harmonics",
                "3",
                "--probe",
                "v(out)",
            ])
            .args(flags)
            .output()
            .unwrap()
    };
    std::fs::write(dir.join("d.sp"), deck).unwrap();
    assert!(run("hb", &[]).status.success());
    let mesh = ["--dtau", "2u", "--points", "16"];
    let cases = [
        (
            "hb",
            [&["--envelope", "--am", "0.5,31250"][..], &mesh].concat(),
        ),
        (
            "rf",
            [&["--engine", "envlp", "--pwl", "0,1;30u,3"][..], &mesh].concat(),
        ),
        (
            "hb",
            vec!["--drive-amplitudes", "0.5,1,2,5", "--drive-source", "V1"],
        ),
    ];
    for (cmd, flags) in &cases {
        let out = run(cmd, flags);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        let msg = String::from_utf8(out.stderr).unwrap();
        assert!(msg.contains(".assert") && msg.contains("drive"), "{msg}");
        assert!(out.stdout.is_empty());
    }
    std::fs::write(dir.join("d.sp"), deck.replace(".assert", ".soa")).unwrap();
    for (cmd, flags) in &cases {
        assert!(run(cmd, flags).status.success());
    }
    std::fs::remove_dir_all(dir).unwrap();
}
