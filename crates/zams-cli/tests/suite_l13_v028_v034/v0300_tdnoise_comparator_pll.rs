#[path = "../v0300/mod.rs"]
mod v0300;
use v0300::*;

#[test]
fn sample_and_jitter_check_the_accepted_mesh() {
    let b = Bench::new();
    // The independent diode changes the adaptive steps but contributes no
    // noise to hold. Its presence must not disable the half-step check.
    let diode = "D9 d9 0 dd
R9 v9 d9 1k
V9 v9 0 SIN(0 1 1meg)
.model dd d(is=1e-14 cjo=1p)
";
    let deck = |file, drive, extra, tran| {
        b.write(
            file,
            &format!(
                "* kT/C\nVin in 0 {drive}\nR4 in hold 2.4k\nCh hold 0 0.1p\n{extra}.tran {tran}\n.end\n"
            ),
        );
    };
    let sine = "SIN(0.6 0.1 1meg)";
    let ramp = "PWL(0 0 2u 1)";
    deck("linear.sp", sine, "", "20n 2u");
    deck("ktc.sp", sine, diode, "20n 2u");
    deck("fine.sp", sine, diode, "20n 2u 0 50p");
    deck("jitter.sp", ramp, diode, "20n 2u");
    deck("jitter_fine.sp", ramp, diode, "10p 2u");
    deck("floor.sp", "0", "", "1e-21 1e-21");

    let sample = &["--sample-phase", "1.6u"][..];
    let jitter = &["--tdnoise", "--threshold", "0.75", "--direction", "rising"][..];
    let run = |file, mode: &[&str], threads, code| {
        let args = [
            "noise",
            "--netlist",
            file,
            "--probe",
            "v(hold)",
            "--json",
            "--threads",
            threads,
        ];
        b.run(&[&args[..], mode].concat(), code)
    };
    let conflict = run("fine.sp", &["--sample-phase", "1.6u", "--tdnoise"], "1", 3);
    assert!(conflict.contains("crossing options conflict with terminal sampling"));
    let unresolved = run("floor.sp", &["--sample-phase", "1e-21"], "1", 5);
    assert!(unresolved.contains("time resolution"), "{unresolved}");
    for (file, mode) in [
        ("linear.sp", sample),
        ("ktc.sp", sample),
        ("jitter.sp", jitter),
    ] {
        for threads in ["1", "4"] {
            let s = run(file, mode, threads, 5);
            assert!(s.contains("mesh differs by more than 2%"), "{s}");
        }
    }
    for (file, mode, quantity, expected) in [
        ("fine.sp", sample, "sigma_v", 2.0353e-4),
        ("jitter_fine.sp", jitter, "jitter_s", 4.051e-10),
    ] {
        let one = run(file, mode, "1", 0);
        let four = run(file, mode, "4", 0);
        assert!(
            (value(&one, quantity) / expected - 1.).abs() < 0.001,
            "{one}"
        );
        let change = value(&one, "mesh_change");
        assert!(change > 0. && change < 0.002, "{one}");
        for key in [
            quantity,
            "nominal",
            "variance",
            "white_variance",
            "flicker_variance",
            "mesh_change",
        ] {
            assert_eq!(
                value(&one, key).to_bits(),
                value(&four, key).to_bits(),
                "{file} {key}"
            );
        }
    }
}

#[test]
fn sampled_rc_noise_resolves_the_tail_before_a_short_final_step() {
    // Five 100 RC steps followed by half an RC. Simple bisection changes
    // sigma by only 0.86% while missing 19% of the equilibrium RMS.
    let b = Bench::new();
    b.write(
        "tail.sp",
        "* hold\nR1 hold 0 1k\nC1 hold 0 1p\n.tran 100n 1u\n.end",
    );
    for threads in ["1", "4"] {
        let s = b.run(
            &[
                "noise",
                "tail.sp",
                "--probe",
                "v(hold)",
                "--sample-phase",
                "500.5n",
                "--threads",
                threads,
                "--json",
            ],
            5,
        );
        assert!(s.contains("mesh differs by more than 2%"), "{s}");
    }
}

#[test]
fn sampled_bsim4_noise_rejects_false_mesh_agreement() {
    let Some(root) = zams_cli::env_compat::OSDI_DIR.get() else {
        return;
    };
    let lib = std::path::PathBuf::from(root).join("osdi/bsim4_ecl.osdi");
    let b = Bench::new();
    let deck = "* NMOS sampler
Vin in 0 0.3
Vg g 0 PULSE(0 1.2 10n 1n 1n 400n 1u)
M1 in g hold 0 mn w=10u l=0.2u
Ch hold 0 1p
.model mn nmos level=54 version=4.8 vth0=0.4 toxe=2.2n u0=0.04 vsat=1e5 k1=0.4 cgso=0.02n cgdo=0.02n cgbo=0 rdsw=100 cjs=1m cjsws=0.1n cjswgs=0.1n
.tran 20n 1.9u
.end";
    b.write("hold.sp", deck);
    let run = |threads, code| {
        b.run(
            &[
                "noise",
                "hold.sp",
                "--probe",
                "v(hold)",
                "--sample-phase",
                "1.8u",
                "--osdi",
                lib.to_str().unwrap(),
                "--threads",
                threads,
                "--json",
            ],
            code,
        )
    };
    for threads in ["1", "4"] {
        let unresolved = run(threads, 5);
        assert!(
            unresolved.contains("mesh") && !unresolved.contains("sigma_v"),
            "{unresolved}"
        );
    }
    b.write("hold.sp", &deck.replace("1.9u", "1.9u 0 0.1n"));
    let one = run("1", 0);
    let four = run("4", 0);
    let ktc = (1.380649e-23_f64 * 300.15 / 1e-12).sqrt();
    assert!((value(&one, "sigma_v") / ktc - 1.).abs() < 0.025, "{one}");
    for key in ["sigma_v", "mesh_change", "variance", "nominal"] {
        assert_eq!(value(&one, key).to_bits(), value(&four, key).to_bits());
    }
}

#[test]
fn finite_tracking_time_ktc() {
    let b = Bench::new();
    for c in [100e-15_f64, 1e-12] {
        let rc = c * 1000.;
        b.write(
            "a.sp",
            &format!(
                "* hold\nR1 hold 0 1k\nC1 hold 0 {c}\n.tran {} {} 0 {}\n.end\n",
                rc / 100.,
                10. * rc,
                rc / 100.
            ),
        );
        for n in [0.5_f64, 10.] {
            let s = b.run(
                &[
                    "noise",
                    "--netlist",
                    "a.sp",
                    "--sample-phase",
                    &(n * rc).to_string(),
                    "--probe",
                    "v(hold)",
                    "--json",
                ],
                0,
            );
            let expected = (1.380649e-23 * 300.15 / c * (1. - (-2. * n).exp())).sqrt();
            assert!((value(&s, "sigma_v") / expected - 1.).abs() < 0.01);
        }
    }
}
#[test]
fn clock_and_offset() {
    let b = Bench::new();
    let deck = "* preamplifier
Vin in 0 0
Voff ref 0 .004
G1 0 out in ref .01
R1 out 0 1k
C1 out 0 100f
Vclk clk 0 pulse(0 1 50p 20p 20p 1n 2n)
.tran 1p 2n 0 1p
.end";
    b.write("a.sp", deck);
    let s = b.run(
        &[
            "noise",
            "--comparator",
            "--netlist",
            "a.sp",
            "--source",
            "Vin",
            "--probe",
            "v(out)",
            "--strobe",
            "1n",
            "--regen-tau",
            "100p",
            "--clock",
            "Vclk",
            "--held",
            "0",
            "--input",
            "v(in)",
            "--json",
        ],
        0,
    );
    assert!((value(&s, "offset_v") - 0.004).abs() < 1e-10);
    assert!((value(&s, "input_sigma_v") / 20.357e-6 - 1.).abs() < 0.01);
    assert_eq!(value(&s, "kickback_charge_c"), 0.);
    b.write(
        "a.sp",
        &deck.replace("Vin in 0 0", "Vin in 0 pulse(0 1 50p 20p 20p 1n 2n)"),
    );
    let args = [
        "noise",
        "--netlist",
        "a.sp",
        "--tdnoise",
        "--probe",
        "v(out)",
        "--threshold",
        "5",
        "--json",
    ];
    let s = b.run(&args, 0);
    assert!((value(&s, "jitter_s") / 3.945e-15 - 1.).abs() < 0.01);
    let s = b.run(&[&args[..], &["--trigger", "v(out)"]].concat(), 0);
    assert_eq!(value(&s, "jitter_s"), 0.);
}
#[test]
fn integer_n_deck_budget_and_invalid_fraction() {
    let b = Bench::new();
    let spec = include_str!("../v0300/plla.json");
    b.write("a.json", spec);
    for f in ["vc30.sp", "pllf.sp", "pllp.sp"] {
        std::fs::copy(
            std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/v0300")
                .join(f),
            b.0.join(f),
        )
        .unwrap();
    }
    let args = ["rf", "--pll-noise", "a.json", "--json"];
    let mut prior = None;
    for n in ["1", "4", "8", "12", "20"] {
        let s = b.run(&[&args[..], &["--threads", n]].concat(), 0);
        let jitter = value(&s, "rms_jitter_s");
        assert!((value(&s, "phase_margin_deg") - 90.).abs() < 1e-10);
        assert!((value(&s, "kvco_hz_per_v") / 24.67652e6 - 1.).abs() < 1e-5);
        assert_eq!(*prior.get_or_insert(jitter), jitter);
    }
    b.write("a.json", &spec.replace("\"n\": 4", "\"n\": 4.5"));
    b.run(&args, 3);
}
#[test]
fn pll_filter_linearizes_at_dc_with_a_startup_ramp() {
    let b = Bench::new();
    let filter = "biased diode
Vdd vdd 0 DC 2
Itest 0 x AC 1
Rz x y 1k
Cz y 0 1n
Rb vdd x 100k
D1 x 0 dx
Rs x ctrl 1k
Cp ctrl 0 10p
.model dx d(is=1e-14)
.end";
    b.write("f.sp", filter);
    b.write(
        "a.json",
        r#"{"n":100,"fref_hz":1e7,"icp_a":1e-4,"kvco_hz_per_v":1e8,
      "offsets_hz":[1e4,3e4,1e5,3e5,1e6,3e6],"filter_deck":"f.sp",
      "s_vco":[1e-10,1e-10,1e-10,1e-10,1e-10,1e-10],
      "s_icp":[1e-24,1e-24,1e-24,1e-24,1e-24,1e-24]}"#,
    );
    let run = |n| {
        let s = b.run(
            &["rf", "--pll-noise", "a.json", "--threads", n, "--json"],
            0,
        );
        ["phase_margin_deg", "rms_jitter_s"].map(|key| value(&s, key).to_bits())
    };
    let dc = run("1");
    assert!(f64::from_bits(dc[0]) > 70.);
    b.write("f.sp", &filter.replace("DC 2", "DC 2 PWL(0 0 1u 2)"));
    assert_eq!(dc, run("1"));
    assert_eq!(dc, run("4"));
}

#[test]
fn loop_bandwidth_guard() {
    let b = Bench::new();
    b.write("a.json",r#"{"n":4,"fref_hz":1000000,"icp_a":0.001,"kvco_hz_per_v":1e7,"offsets_hz":[1e4,5e5],"z_ohm":[[1000,0],[1000,0]],"s_icp":[0,0],"s_vco":[0,0],"s_vf":[0,0]}"#);
    let s = b.run(&["rf", "--pll-noise", "a.json", "--json"], 5);
    assert!(s.contains("fref/10"));
}

#[test]
fn pll_keeps_full_turns_before_exact_and_interpolated_unity_gain() {
    let b = Bench::new();
    // G = -j Z / f. The phases are -180, -270, -360, -450, -450
    // degrees. Cross at 4 Hz or between 4 and 5 Hz.
    for z in [4, 8] {
        b.write(
            "a.json",
            &format!(
                r#"{{"n":1,"fref_hz":100,"icp_a":1,"kvco_hz_per_v":{},
                "offsets_hz":[1,2,3,4,5],"z_ohm":[[0,-2],[-4,0],[0,6],[{z},0],[2.5,0]],
                "s_icp":[0,0,0,0,0],"s_vco":[1,1,1,1,1],"s_vf":[0,0,0,0,0],
                "limits":{{"min_phase_margin_deg":30}}}}"#,
                std::f64::consts::TAU
            ),
        );
        let s = b.run(&["rf", "--pll-noise", "a.json", "--json"], 5);
        assert!(s.contains("nonpositive PLL phase margin"), "{s}");
    }
}

#[test]
fn multiple_unity_crossings_use_highest_frequency_and_lowest_margin() {
    let b = Bench::new();
    let args = ["rf", "--pll-noise", "a.json", "--json"];
    // G = -j Z * 100 kHz / f. Only the rising crossing has the
    // minimum 45-degree margin. Choose |G(f)| = 3 at that lobe.
    let spec = |f: f64, final_gain: f64| {
        let z = 3. * f / (std::f64::consts::SQRT_2 * 1e5);
        format!(
            r#"{{"n":1,"fref_hz":2e7,"icp_a":1,"kvco_hz_per_v":{},
        "offsets_hz":[1e5,2e5,{f},{}],"z_ohm":[[2,0],[1,-1],[{z},-{z}],[{},0]],
        "s_icp":[0,0,0,0],"s_vco":[0,0,0,0],"s_vf":[0,0,0,0]}}"#,
            std::f64::consts::TAU * 1e5,
            2. * f,
            2. * f * final_gain / 1e5
        )
    };
    b.write("a.json", &spec(6e5, 1. / 3.));
    let s = b.run(&args, 0);
    assert!((value(&s, "unity_gain_hz") / 6e5 - 2f64.sqrt()).abs() < 1e-12);
    assert!((value(&s, "phase_margin_deg") - 45.).abs() < 1e-10);
    b.write("a.json", &spec(3e6, 1. / 3.));
    let s = b.run(&args, 5);
    assert!(s.contains("INCONCLUSIVE") && s.contains("fref/10"));

    // The grid can also end above unity without a final falling crossing.
    b.write("a.json", &spec(3e6, 2.));
    let s = b.run(&args, 5);
    assert!(s.contains("fref/10"));
}

#[test]
fn sine_crossing_requires_headroom_for_noise() {
    let b = Bench::new();
    // Independent RC noise gives about 0.2 mV rms at the sine peak.
    b.write(
        "a.sp",
        "* sine\nV1 in 0 sin(0 1 1g)\nR1 ref 0 1k\nC1 ref 0 100f\n.tran 1p 1n 0 1p\n.end\n",
    );
    let args = [
        "noise",
        "--netlist",
        "a.sp",
        "--tdnoise",
        "--probe",
        "v(in,ref)",
        "--json",
        "--threshold",
    ];
    let s = b.run(&[&args[..], &["0.99995"]].concat(), 5);
    assert!(s.contains("INCONCLUSIVE") && s.contains("grazing"), "{s}");
    // Even perfect cancellation in the delay cannot restore a missed edge.
    let s = b.run(
        &[&args[..], &["0.99995", "--trigger", "v(in,ref)"]].concat(),
        5,
    );
    assert!(s.contains("grazing"));
    // At 0.5 V the rising crossing is at T/12 with slope omega*cos(pi/6).
    let sigma = (1.380649e-23_f64 * 300.15 / 100e-15 * (1. - (-2_f64 * 10. / 12.).exp())).sqrt();
    let expected = sigma / (std::f64::consts::TAU * 1e9 * 0.75_f64.sqrt());
    let mut prior = None;
    for n in ["1", "4", "12"] {
        let s = b.run(&[&args[..], &["0.5", "--threads", n]].concat(), 0);
        let jitter = value(&s, "jitter_s");
        assert!((jitter / expected - 1.).abs() < 0.01, "{s}");
        assert_eq!(*prior.get_or_insert(jitter.to_bits()), jitter.to_bits());
    }
}

#[test]
fn grazing_and_flicker() {
    let b = Bench::new();
    b.write(
        "a.sp",
        "* grazing\nV1 in 0 PWL(0 -1n 1n 1n)\nR1 in 0 1k\n.tran 1p 1n 0 1p\n.end\n",
    );
    let s = b.run(
        &[
            "noise",
            "--netlist",
            "a.sp",
            "--tdnoise",
            "--probe",
            "v(in)",
            "--threshold",
            "0",
            "--json",
        ],
        5,
    );
    assert!(s.contains("grazing crossing"));
    b.write("a.sp","* diode\nI1 0 out 100u\nD1 out 0 dm\n.model dm d(is=1e-15 kf=1e-12 af=1)\nC1 out 0 1p\n.tran 1p 1n 0 1p\n.end\n");
    let mut prior = None;
    for n in ["1", "4", "8", "12", "20"] {
        let s = b.run(
            &[
                "noise",
                "--netlist",
                "a.sp",
                "--sample-phase",
                "1n",
                "--probe",
                "v(out)",
                "--flicker",
                "--threads",
                n,
                "--json",
            ],
            0,
        );
        let v = value(&s, "variance");
        assert!(value(&s, "flicker_variance") > 0.);
        assert!((v - value(&s, "white_variance") - value(&s, "flicker_variance")).abs() < 1e-23);
        assert_eq!(*prior.get_or_insert(v), v);
    }
}

#[test]
fn analytical_loop_shares_and_limit() {
    let b = Bench::new();
    let tau = std::f64::consts::TAU;
    let kv = tau * 4. * 1000.;
    // At 1 kHz G = -j. Choose inputs giving one rad²/Hz each.
    let spec = format!(
        r#"{{"n":4,"fref_hz":1e5,"icp_a":1,"kvco_hz_per_v":{kv},
        "offsets_hz":[1000,2000],"s_ref":[0.125,0],"s_div":[0.125,0],
        "s_vco":[2,0],"z_ohm":[[1,0],[1,0]],"s_icp":[{0},0],"s_vf":[{0},0],
        "limits":{{"max_jitter_s":1e-6}}}}"#,
        2. / (tau * 4.).powi(2)
    );
    b.write("spec.json", &spec);
    let s = b.run(&["rf", "--pll-noise", "spec.json", "--json"], 1);
    for key in ["reference", "divider", "vco", "filter", "charge_pump"] {
        assert!((value(&s, key) - 1.).abs() < 1e-12);
    }
    assert!((value(&s, "rms_jitter_s") - 50. / (tau * 4e5)).abs() < 1e-15);
    assert!(value(&s, "margin") < 0.);
}

#[test]
fn issue_1456_transient_noise_starts_from_uic_charge() {
    let b = Bench::new();
    let rc = "V1 in 0 PULSE(1 0 4n 1p 1p 4n 100n)\nR1 in o 1k";
    let diode = "V1 in 0 1\nR1 in o 10k\nD1 o 0 dm\n.model dm d is=1e-14";
    for (body, ic, mode, nominal, key, sigma) in [
        (
            rc,
            0.,
            &["--tdnoise", "--threshold", "0.5", "--direction", "rising"][..],
            1e-9 * std::f64::consts::LN_2,
            "jitter_s",
            1.1143e-13,
        ),
        (
            rc,
            0.,
            &["--sample-phase", "0.7n"],
            1. - (-0.7_f64).exp(),
            "sigma_v",
            5.587e-5,
        ),
        (
            rc,
            0.25,
            &["--sample-phase", "0.7n"],
            1. - 0.75 * (-0.7_f64).exp(),
            "sigma_v",
            5.587e-5,
        ),
        (
            diode,
            0.,
            &["--sample-phase", "2n"],
            0.18127,
            "sigma_v",
            36.96e-6,
        ),
    ] {
        b.write(
            "uic.sp",
            &format!("* cold start\n{body}\nC1 o 0 1p ic={ic}\n.tran 5p 12n uic\n.end\n"),
        );
        let run = |threads| {
            let args = [
                "noise",
                "--netlist",
                "uic.sp",
                "--probe",
                "v(o)",
                "--threads",
                threads,
            ];
            b.run(&[&args[..], mode].concat(), 0)
        };
        let one = run("1");
        assert!(
            (value(&one, "nominal") / nominal - 1.).abs() < 1e-4,
            "{one}"
        );
        assert!((value(&one, key) / sigma - 1.).abs() < 0.005, "{one}");
        for workers in ["4", "8"] {
            assert_eq!(one, run(workers));
        }
    }
}
