#[path = "../v0300/mod.rs"]
mod v0300;
use v0300::*;
use zams_cli::xwf2::Writer;

fn recording(data: &[f64]) -> Bench {
    let b = Bench::new();
    let mut w = Writer::new(
        std::fs::File::create(b.0.join("a.zwf")).unwrap(),
        &[
            "time_s".into(),
            "v(x)".into(),
            "v(clk)".into(),
            "v(ramp)".into(),
        ],
    )
    .unwrap();
    for (i, &v) in data.iter().enumerate() {
        w.row(&[i as f64, v, (i % 2) as f64, i as f64]).unwrap();
    }
    w.finish().unwrap();
    b
}

#[test]
fn coherent_distortion_and_limits() {
    let y: Vec<_> = (0..=1024)
        .map(|k| {
            let a = std::f64::consts::TAU * 13. * k as f64 / 1024.;
            a.sin() + 0.01 * (2. * a).sin() + 0.001 * (7. * a).sin()
        })
        .collect();
    let b = recording(&y);
    let args = [
        "wave",
        "fft",
        "a.zwf",
        "--probe",
        "v(x)",
        "--sample-rate",
        "1",
        "--bin",
        "13",
        "--samples",
        "1024",
        "--json",
    ];
    for n in ["1", "4", "8", "12", "20"] {
        let s = b.run(
            &[
                &args[..],
                &[
                    "--threads",
                    n,
                    "--min-enob",
                    "6",
                    "--min-sndr",
                    "39",
                    "--min-sfdr",
                    "39",
                    "--max-thd",
                    "-39",
                ],
            ]
            .concat(),
            0,
        );
        assert!(s.contains("\"status\":\"PASS\"") && !s.contains("\"bins\""));
        assert!((value(&s, "thd_dbc") + 40.).abs() < 1e-10);
        assert!((value(&s, "snr_db") - 60.).abs() < 1e-10);
        assert!((value(&s, "sndr_db") - 39.95678626217).abs() < 1e-9);
    }
    let s = b.run(
        &[
            &args[..],
            &["--min-enob", "14", "--window", "hann", "--bins"],
        ]
        .concat(),
        1,
    );
    assert!(s.contains("\"bins\"") && value(&s, "margin") < 0.);
    let flat = recording(&[0.; 1024]);
    let s = flat.run(&[&args[..], &["--min-sndr", "10"]].concat(), 5);
    assert!(s.contains("\"sndr_db\":null"));
}
#[test]
fn strobe_and_undersampling() {
    let b = recording(
        &(0..512)
            .map(|i| ((i / 2) as f64 * std::f64::consts::TAU * 5. / 256.).sin())
            .collect::<Vec<_>>(),
    );
    let s = b.run(
        &[
            "wave",
            "fft",
            "a.zwf",
            "--probe",
            "v(x)",
            "--sample-rate",
            "0.5",
            "--bin",
            "5",
            "--strobe",
            "v(clk)",
            "--threshold",
            "0.5",
            "--edge",
            "rising",
            "--json",
        ],
        0,
    );
    assert_eq!(value(&s, "samples"), 256.);
    let b = recording(&[0., 1., 2., 3.]);
    let s = b.run(
        &[
            "wave",
            "linearity",
            "a.zwf",
            "--probe",
            "v(x)",
            "--method",
            "histogram",
            "--bits",
            "11",
            "--json",
        ],
        5,
    );
    assert!(s.contains("INCONCLUSIVE"));
}
#[test]
fn coincident_strobe_samples_the_settled_conversion_on_either_edge() {
    let b = Bench::new();
    for (edge, low, high) in [("rising", 0., 1.), ("falling", 1., 0.)] {
        let mut w = Writer::new(
            std::fs::File::create(b.0.join("a.zwf")).unwrap(),
            &[
                "time_s".into(),
                "r(code)".into(),
                "r(dac)".into(),
                "v(clk)".into(),
            ],
        )
        .unwrap();
        let (mut code, mut dac) = (128., 0.);
        for i in 0..64 {
            let t = i as f64;
            w.row(&[t, code, dac, low]).unwrap();
            if i % 2 == 1 {
                // The clock can change one delta before the conversion settles.
                w.row(&[t, code, dac, high]).unwrap();
            }
            code = (128.5 + 100. * (std::f64::consts::TAU * 3. * t / 64.).sin()).floor()
                + 8. * (i % 2) as f64;
            dac = if i == 3 { 3.8 } else { t.min(7.) };
            w.row(&[t, code, dac, high]).unwrap();
        }
        w.finish().unwrap();
        let strobe = ["--strobe", "v(clk)", "--threshold", "0.525", "--edge", edge];
        let fft = b.run(
            &[
                &[
                    "wave",
                    "fft",
                    "a.zwf",
                    "--probe",
                    "r(code)",
                    "--sample-rate",
                    "1",
                    "--bin",
                    "3",
                    "--min-enob",
                    "5",
                ][..],
                &strobe,
            ]
            .concat(),
            1,
        );
        assert!((value(&fft, "enob") - 3.8476).abs() < 1e-4);
        let levels = b.run(
            &[
                &[
                    "wave",
                    "linearity",
                    "a.zwf",
                    "--probe",
                    "r(dac)",
                    "--bits",
                    "3",
                    "--samples",
                    "8",
                ][..],
                &strobe,
            ]
            .concat(),
            0,
        );
        assert!((value(&levels, "max_dnl_lsb") - 0.8).abs() < 1e-12);
    }
}

#[test]
fn finite_duration_strobe_still_interpolates_the_probe() {
    // At the midpoints the four samples are exactly 0, 1, 2 and 3.
    let b = recording(&[0., 0., 0., 2., 2., 2., 3., 3.]);
    let levels = b.run(
        &[
            "wave",
            "linearity",
            "a.zwf",
            "--probe",
            "v(x)",
            "--bits",
            "2",
            "--strobe",
            "v(clk)",
            "--threshold",
            "0.5",
            "--edge",
            "rising",
        ],
        0,
    );
    assert_eq!(value(&levels, "max_dnl_lsb"), 0.);
}

#[test]
fn ramp_and_nonmonotonic_levels() {
    let args = [
        "wave",
        "linearity",
        "a.zwf",
        "--probe",
        "v(x)",
        "--bits",
        "2",
        "--json",
    ];
    let b = recording(&[0., 1., 0.9, 3.]);
    let s = b.run(&args, 0);
    assert!(s.contains("\"monotonic\":false"));
    assert_eq!(value(&s, "max_dnl_lsb"), 1.1);
    let b = recording(&[0., 0., 1., 1., 3., 3.]);
    let s = b.run(
        &[&args[..], &["--method", "transition", "--input", "v(ramp)"]].concat(),
        0,
    );
    assert_eq!(value(&s, "missing_codes"), 1.);
    assert_eq!(value(&s, "max_dnl_lsb"), 1.);
}

#[test]
fn transition_ramp_keeps_both_sides_of_adaptive_code_edges() {
    let b = Bench::new();
    let measure = |trips: [f64; 7], status| {
        let mut w = Writer::new(
            std::fs::File::create(b.0.join("adc.zwf")).unwrap(),
            &["time_s".into(), "v(ramp)".into(), "r(code)".into()],
        )
        .unwrap();
        for (i, v) in trips.into_iter().enumerate() {
            let t = (i + 1) as f64;
            // The input can also round to the same value at the next time.
            w.row(&[t, v, i as f64]).unwrap();
            w.row(&[t, v, (i + 1) as f64]).unwrap();
            w.row(&[t.next_up(), v, (i + 1) as f64]).unwrap();
        }
        w.finish().unwrap();
        b.run(
            &[
                "wave",
                "linearity",
                "adc.zwf",
                "--probe",
                "r(code)",
                "--bits",
                "3",
                "--method",
                "transition",
                "--input",
                "v(ramp)",
            ],
            status,
        )
    };
    let mut trips = [0.1, 0.2, 0.3, 0.43, 0.5, 0.6, 0.7];
    let s = measure(trips, 0);
    for metric in ["max_dnl_lsb", "max_inl_lsb"] {
        assert!((value(&s, metric) - 0.3).abs() < 1e-12, "{s}");
    }
    assert_eq!(value(&s, "missing_codes"), 0.);
    assert!(s.contains("\"monotonic\":true"));
    trips.swap(2, 3);
    measure(trips, 3);
    measure([0.1; 7], 3);
}

#[test]
fn cdac_binary_carry_unit_mismatch() {
    // Independent unit-error axes. At midscale every unit changes state.
    let mut variance = 0.;
    let sigma = 1e-5;
    for unit in 1usize..64 {
        let bit = 1 << unit.ilog2();
        let data: Vec<_> = (0..64)
            .map(|k| k as f64 + if k & bit != 0 { sigma } else { 0. })
            .collect();
        let b = recording(&data);
        let s = b.run(
            &[
                "wave",
                "linearity",
                "a.zwf",
                "--probe",
                "v(x)",
                "--bits",
                "6",
            ],
            0,
        );
        variance += value(&s, "midscale_dnl_lsb").powi(2);
    }
    assert!((variance.sqrt() / (63f64.sqrt() * sigma) - 1.).abs() < 0.02);
}

#[test]
fn full_scale_sine_histogram() {
    // Uniform phase produces arcsine-distributed code counts. The inverse
    // CDF should recover equally spaced thresholds despite the end bins.
    let y: Vec<_> = (0..65536)
        .map(|k| {
            let phase = (k as f64 + 0.5) * std::f64::consts::TAU / 65536.;
            (4. * (1. + phase.sin())).floor()
        })
        .collect();
    let b = recording(&y);
    let mut prior = None;
    for n in ["1", "4", "8", "12", "20"] {
        let s = b.run(
            &[
                "wave",
                "linearity",
                "a.zwf",
                "--probe",
                "v(x)",
                "--method",
                "histogram",
                "--fit",
                "best",
                "--bits",
                "3",
                "--threads",
                n,
            ],
            0,
        );
        assert!(value(&s, "max_dnl_lsb") < 0.001 && value(&s, "max_inl_lsb") < 0.001);
        assert_eq!(prior.get_or_insert(s.clone()), &s);
    }
}
