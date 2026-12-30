//! Exercise the real SPICE solver through the public result/2 CLI.
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "support/test_dir.rs"]
mod test_dir;

use std::{fs, process::Command};

const INVERTER: &str = "* Resistor-loaded MOS1 inverter
.param vin=1 vt=0.5 width=1u
.options gmin=0 reltol=1e-11 abstol=1e-16 vntol=1e-13
Vdd rail 0 2
Vin in 0 {vin}
Rload rail out 1k
M1 out in 0 0 nm w={width} l=1u
.model nm nmos(level=1 vto={vt} kp=1m lambda=0 is=0)
.op
.end
";

fn run(deck: &str, command: &str, args: &[&str], code: i32) -> String {
    run_with_files(deck, &[], command, args, code)
}

fn run_with_files(
    deck: &str,
    files: &[(&str, &str)],
    command: &str,
    args: &[&str],
    code: i32,
) -> String {
    let dir = test_dir::create("yield");
    fs::write(dir.join("cell.sp"), deck).unwrap();
    for (name, contents) in files {
        fs::write(dir.join(name), contents).unwrap();
    }
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    if let Some(pair) = args.windows(2).find(|pair| pair[0] == "--threads") {
        cmd.env("RAYON_NUM_THREADS", pair[1]);
    }
    let output = cmd
        .current_dir(&dir)
        .env("XDG_CACHE_HOME", dir.join("cache"))
        .args([command, "cell.sp"])
        .args(args)
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    assert_eq!(output.status.code(), Some(code), "{args:?} {output:?}");
    assert!(
        !String::from_utf8_lossy(&output.stderr).contains("panicked"),
        "{output:?}"
    );
    String::from_utf8(output.stdout).unwrap()
}

fn inverter_args(probe: &str) -> [&str; 11] {
    [
        "--probe",
        probe,
        "--vary",
        "vt=20m",
        "--lower",
        "1.82",
        "--samples",
        "512",
        "--target-sigma",
        "4.4",
        "--json",
    ]
}

#[test]
fn explicit_ground_matches_implicit_ground_and_rejects_differential_probes() {
    let probe = |label, code| run(INVERTER, "yield", &inverter_args(label), code);
    assert_eq!(probe("v(out,0)", 0), probe("v(out)", 0));
    assert!(probe("v(out,in)", 2).contains("single node voltage to ground"));
}

#[test]
fn model_files_preserve_symbolic_bindings_and_reject_selected_random_draws() {
    let model = INVERTER
        .lines()
        .find(|line| line.starts_with(".model"))
        .unwrap();
    let args = inverter_args("v(out)");
    let inline = run(INVERTER, "yield", &args, 0);
    let library = ".lib tt
.include 'model.inc'
.endl
.lib ss
.param noise=agauss(0,1,1)
.endl";
    let files = [("model.inc", model), ("corners.lib", library)];
    for directive in [
        ".include 'model.inc'",
        ".lib corners.lib TT",
        ".if 1\n.lib corners.lib tt\n.else\n.include missing.inc\n.endif",
    ] {
        let deck = INVERTER.replace(model, directive);
        assert_eq!(run_with_files(&deck, &files, "yield", &args, 0), inline);
    }
    let random_corner = INVERTER.replace(model, ".lib corners.lib ss");
    let text = run_with_files(&random_corner, &files, "yield", &args, 3);
    assert!(text.contains("random variations"), "{text}");

    let deck = INVERTER.replace(model, ".if 1\n.include model.inc\n.endif");
    for draw in ["agauss(1m,1u,1)", "GaUsS(1m,0.1,1)", "mc(1m,0.1)"] {
        let contents = model.replace("kp=1m", &format!("kp={{{draw}}}"));
        let text = run_with_files(&deck, &[("model.inc", &contents)], "yield", &args, 3);
        assert!(text.contains("random variations"), "{text}");
        assert!(!text.contains("\"p_fail\""), "{text}");
    }
}

#[test]
fn yield_help_distinguishes_the_two_probability_intervals() {
    let help = run(INVERTER, "yield", &["--help"], 0);
    for label in [
        "empirical 95% CI",
        "normal approximation",
        "empirical_ci_low",
        "empirical_ci_high",
        "conservative 95% Chernoff bound",
        "ci_low and ci_high",
    ] {
        assert!(help.contains(label), "{help}");
    }
}

#[test]
fn resistor_spread_uses_the_card_value_before_temperature_scaling() {
    let estimate = |value, threads, code| {
        let deck = format!(
            "divider\n.param r=1k\nV1 in 0 3\nR1 in out {value}\nR2 out 0 2k\n.temp 100\n.end\n"
        );
        run(
            &deck,
            "yield",
            &[
                "--node",
                "out",
                "--vary",
                "r=150",
                "--lower",
                "1.4",
                "--target-sigma",
                "5",
                "--threads",
                threads,
                "--json",
            ],
            code,
        )
    };
    for (card, factor) in [
        ("{r} tc1=2m", 1.146),
        ("{r} tc1=0", 1.),
        ("{r} dtemp=0", 1.),
        ("r={r}", 1.),
        ("tc1=2m r={r} dtemp=5", 1.156),
    ] {
        let one = estimate(card, "1", 0);
        assert_eq!(one, estimate(card, "4", 0), "{card}");
        let s = &json::parse(&one)["summary"];
        let limit = (3. / 1.4 - 1.) * 2000. / factor;
        let beta = (limit - 1000.) / 150.;
        assert!((s["nominal_value"].number() - 6000. / (2000. + 1000. * factor)).abs() < 1e-12);
        assert!((s["beta_form"].number() - beta).abs() < 1e-7, "{one}");
        assert!((s["sigma_equiv"].number() - beta).abs() < 0.01, "{one}");
    }
    for card in ["1k dtemp={r}", "{r} tc1={r}", "r={2*r}"] {
        let refusal = estimate(card, "1", 3);
        assert!(!refusal.contains("\"p_fail\""), "{refusal}");
    }
}

const TAPPED_INVERTER: &str = "* CMOS inverter with an input tap
.param vb=0.5
V1 in 0 {vb}
Vdd vdd 0 1.8
M1 a in vdd vdd p W=5u L=1u
M2 a in 0 0 n W=2u L=1u
R1 in y 50k
R2 y a 15k
.model n nmos(level=1 vto=0.4 kp=200u lambda=0.05)
.model p pmos(level=1 vto=-0.4 kp=80u lambda=0.05)
.op
.end";

#[test]
fn yield_keeps_the_nearer_crossing_when_projection_switches_sides() {
    let estimate = |workers| {
        run(
            TAPPED_INVERTER,
            "yield",
            &[
                "--node",
                "y",
                "--vary",
                "vb=0.1",
                "--lower",
                "1.3",
                "--target-sigma",
                "6",
                "--threads",
                workers,
                "--json",
            ],
            1,
        )
    };
    let report = estimate("1");
    assert_eq!(report, estimate("4"));
    assert_eq!(report, estimate("8"));
    // The DC crossings are at 0.85742 V and -0.20840 V. The +6 sigma
    // start already fails, even though its tangent points past nominal.
    let s = &json::parse(&report)["summary"];
    assert!((s["mpp"].at(0) - 3.5742).abs() < 1e-3, "{report}");
    assert!(
        (s["p_fail"].number() / 1.756e-4 - 1.).abs() < 0.1,
        "{report}"
    );
}

fn tapped_ais(extra: &[&str], code: i32) -> String {
    let deck = TAPPED_INVERTER.replace("vb=0.5", "vb=agauss(0.5,0.1,1)");
    let estimate = |workers| {
        let mut args = vec![
            "--method",
            "ais",
            "--spec",
            "v(y) > 1.3",
            "--runs",
            "512",
            "--threads",
            workers,
            "--json",
        ];
        args.extend_from_slice(extra);
        run(&deck, "mc", &args, code)
    };
    let report = estimate("1");
    assert_eq!(report, estimate("4"));
    assert_eq!(report, estimate("8"));
    report
}

#[test]
fn ais_withholds_a_single_proposal_that_misses_a_closer_failure() {
    let report = tapped_ais(&[], 4);
    assert!(report.contains("closer failure"), "{report}");
    assert!(!report.contains("\"p_fail\""));
}

#[test]
fn ais_checks_opposite_side_after_discovering_all_specs() {
    // The tap search goes left. A second center at -4 sigma still misses
    // the tap failure at +3.5742 sigma.
    let missed = tapped_ais(&["--spec", "v(in) > 0.1"], 4);
    assert!(missed.contains("closer failure"), "{missed}");
    assert!(!missed.contains("\"p_fail\""));

    // A second center at +3.5 sigma covers the missing side of the union.
    let covered = tapped_ais(&["--spec", "v(in) < 0.85"], 0);
    assert!(covered.contains("\"p_fail\""), "{covered}");
}

#[test]
fn ais_withholds_when_the_opposite_center_is_too_far_away() {
    // At +8 sigma the input limit leaves the tap failure at +3.5742 sigma uncovered.
    let report = tapped_ais(&["--spec", "v(in) < 1.3"], 4);
    assert!(report.contains("closer failure"), "{report}");
    assert!(!report.contains("\"p_fail\""));
}

#[test]
fn yield_checks_inside_a_safe_axis_start_beyond_a_failure_band() {
    let deck = "* paired divider
.param r=1400
V1 in 0 1
R1 in x {r}
R2 x 0 1k
R3 x y 1k
R4 y 0 {r}
.op
.end";
    let report = run(
        deck,
        "yield",
        &[
            "--node",
            "y",
            "--vary",
            "r=300",
            "--lower",
            "0.161",
            "--target-sigma",
            "4.5",
            "--json",
        ],
        1,
    );
    // With x = r / 1k, V(y) = x / (1 + 3x + x^2). At -6 sigma the
    // voltage is back above the limit, beyond the pole at x = -0.382.
    let s = &json::parse(&report)["summary"];
    assert!((s["mpp"].at(0) + 3.501875).abs() < 1e-5, "{report}");
}

#[test]
fn nonlinear_mos1_tail_and_mpp_are_bit_exact_across_workers() {
    // At nominal and at each boundary the MOS is saturated. With R*KP=1,
    // Vout=2-(Vin-Vt)^2/2. Overdrive is 0.5 + 0.012*u0 - 0.016*u1,
    // so its standard deviation is 20 mV and the MPP direction is (0.6,-0.8).
    // The transfer is monotone, so the exact failure probability is Phi(-beta).
    for (lower, beta, exact) in [
        ("1.82595", 4.5, 3.397_673_124_730_054e-6),
        ("1.82", 5., 2.866_515_718_791_933e-7),
        ("1.8078", 6., 9.865_876_450_376_98e-10),
    ] {
        let estimate = |workers| {
            run(
                INVERTER,
                "yield",
                &[
                    "--node",
                    "out",
                    "--vary",
                    "vin=12m",
                    "--vary",
                    "vt=16m",
                    "--lower",
                    lower,
                    "--target-sigma",
                    "4.4",
                    "--threads",
                    workers,
                    "--samples",
                    "16384",
                    "--seed",
                    "63",
                    "--json",
                ],
                0,
            )
        };
        let one = estimate("1");
        assert_eq!(one, estimate("4"));
        let doc = json::parse(&one);
        assert_eq!(doc["schema"].string(), "zams.result/2");
        assert_eq!(doc["status"].string(), "PASS");
        let s = &doc["summary"];
        let p = s["p_fail"].number();
        let sigma = s["sigma_equiv"].number();
        let cov = s["cov"].number();
        let low = s["empirical_ci_low"].number();
        let high = s["empirical_ci_high"].number();
        eprintln!(
            "beta={beta} p_fail={p:e} exact={exact:e} sigma_equiv={sigma} CoV={cov} \
             empirical 95% CI=[{low:e}, {high:e}] relative width={:.2}%",
            100. * (high - low) / exact
        );
        assert!((s["nominal_value"].number() - 1.875).abs() < 1e-10);
        assert_eq!(s["variations"].array()[0]["name"].string(), "vin");
        assert_eq!(s["variations"].array()[1]["name"].string(), "vt");
        assert!((s["mpp"].at(0) - 0.6 * beta).abs() < 1e-9);
        assert!((s["mpp"].at(1) + 0.8 * beta).abs() < 1e-9);
        assert!((s["beta_form"].number() - beta).abs() < 1e-9);
        for key in ["p_form", "p_sorm"] {
            assert!((s[key].number() / exact - 1.).abs() < 1e-7);
        }
        assert!((p / exact - 1.).abs() < 0.03);
        assert!((sigma - beta).abs() < 0.006);
        assert!((0.0..0.03).contains(&cov));
        let se = s["standard_error"].number();
        assert!((se / p - cov).abs() < 1e-14);
        assert_eq!(s["confidence_level"].number(), 0.95);
        assert_eq!(s["ci_method"].string(), "chernoff");
        assert!(s["ci_low"].number() <= exact && exact <= s["ci_high"].number());
        assert!(s["ci_low"].number() < low && high < s["ci_high"].number());
        assert_eq!(s["empirical_ci_method"].string(), "normal_approximation");
        assert_eq!(low, p - 1.96 * se);
        assert_eq!(high, p + 1.96 * se);
        assert!(low > 0. && low <= exact && exact <= high);
        assert!((high - low) / exact < 0.25);
        assert_eq!(s["samples"].number(), 16384.);
        assert!(s["spice_evaluations"].number() > 16384.);
        let check = &doc["checks"].array()[0];
        assert_eq!(check["value"].number(), sigma);
        assert_eq!(check["min"].number(), 4.4);
    }
}

#[test]
fn window_grades_the_sampled_union_and_counts_both_edge_searches() {
    let deck = "Supply variation in a voltage divider
.param supply=1
Vin in 0 {supply}
R1 in out 1k
R2 out 0 1k
.op
.end";
    let args = [
        "--probe",
        "v(out)",
        "--lower",
        "350m",
        "--upper",
        "655m",
        "--vary",
        "supply=0.1",
        "--target-sigma",
        "2.95",
    ];
    // The nearest boundary is 3 sigma away, but the two tails together miss
    // the target. Each affine search has three starts and one step per start.
    let mut machine = args.to_vec();
    machine.push("--json");
    let doc = json::parse(&run(deck, "six-sigma", &machine, 1));
    assert_eq!(doc["status"].string(), "FAIL");
    assert_eq!(doc["exit_code"].number(), 1.);
    assert_eq!(doc["checks"].array()[0]["status"].string(), "FAIL");
    let s = &doc["summary"];
    assert_eq!(s["nominal_value"].number(), 0.5);
    assert!((s["beta_form"].number() - 3.).abs() < 1e-9);
    assert!((s["p_fail"].number() / 0.002_317_501 - 1.).abs() < 0.08);
    assert!(s["sigma_equiv"].number() < 2.95);
    assert_eq!(s["spice_evaluations"].number(), 4096. + 3. * 6.);
    let text = run(deck, "yield", &args, 1);
    for label in [
        "FAIL",
        "nominal",
        "MPP (sigma)",
        "supply=",
        "beta_form=",
        "p_fail=",
        "sigma_equiv=",
        "empirical 95% CI (normal approximation)",
        "conservative 95% CI (Chernoff)",
        "CoV=",
        "SPICE evaluations=4114",
    ] {
        assert!(text.contains(label), "{text}");
    }
}

#[test]
fn terminal_voltage_includes_the_step_and_lognormal_supply() {
    let deck = "Voltage step relative to a lognormal supply
.param supply=1
Vdd rail 0 {supply}
Vstep out rail PULSE(0 0.1 100p 100p 100p 5n 12n)
Rload out 0 1k
.tran 100p 2n
.end";
    let doc = json::parse(&run(
        deck,
        "yield",
        &[
            "--analysis",
            "tran",
            "--node",
            "out",
            "--lognormal",
            "supply=0.05",
            "--lower",
            "900m",
            "--samples",
            "1024",
            "--target-sigma",
            "4",
            "--json",
        ],
        0,
    ));
    let s = &doc["summary"];
    // At 2 ns the output is exp(0.05*u) + 0.1 V.
    assert!((s["nominal_value"].number() - 1.1).abs() < 1e-12);
    assert!((s["mpp"].at(0) - 0.8_f64.ln() / 0.05).abs() < 1e-9);
}

#[test]
fn transient_inverter_mpp_matches_the_simulated_resistance_limit() {
    let deck = "* resistor-loaded inverter
.param r=10k
Vdd vdd 0 1.8
V1 in 0 PULSE(0 1.8 1n .1n .1n 20n 40n)
R1 vdd out {r}
M1 out in 0 0 nm w=2u l=.5u
.model nm nmos(level=1 vto=.5 kp=200u cgso=.3n cgdo=.3n cj=1m)
C1 out 0 6f
.tran .1n 21.5n
.end";
    let simulate = |u: f64| {
        let point = deck.replace("r=10k", &format!("r={}", 10000. + 400. * u));
        let wave = run(&point, "sim", &["--probe", "v(out)"], 0);
        wave.lines()
            .last()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap()
    };
    for limit in ["1.7915", "1.7910", "1.7905", "1.7900", "1.7895", "1.7890"] {
        let estimate = |threads| {
            run(
                deck,
                "yield",
                &[
                    "--analysis",
                    "tran",
                    "--node",
                    "out",
                    "--vary",
                    "r=400",
                    "--lower",
                    limit,
                    "--samples",
                    "256",
                    "--target-sigma",
                    "0.2",
                    "--threads",
                    threads,
                    "--json",
                ],
                0,
            )
        };
        let report = estimate("4");
        if limit == "1.7905" {
            assert_eq!(report, estimate("1"));
        }
        let beta = json::parse(&report)["summary"]["beta_form"].number();
        let lower = limit.parse::<f64>().unwrap();
        // The voltage falls monotonically. Bracket the root within 0.01 sigma.
        assert!(
            simulate(beta - 0.01) > lower && simulate(beta + 0.01) < lower,
            "{report}"
        );
    }
}

#[test]
fn transient_rectifier_finds_the_load_limit_with_and_without_junction_charge() {
    let charged = "Half-wave rectifier
.param r=1k
V1 in 0 SIN(0 2 10meg)
D1 in out dd
C1 out 0 100p
R1 out 0 {r}
.model dd d(is=1e-14 cjo=1p tt=1n)
.tran 5n 500n 0 1n
.end";
    let no_charge = charged.replace(" cjo=1p tt=1n", "");
    let no_tmax = charged.replace(" 0 1n", "");
    for (deck, r, seed) in [
        (charged, 1060, "63"),
        (charged, 1090, "63"),
        (charged, 940, "7"),
        (charged, 910, "63"),
        (no_charge.as_str(), 1090, "63"),
        (no_tmax.as_str(), 1090, "63"),
    ] {
        // The terminal voltage increases with load resistance. Set the
        // bound with a tighter independent solve at a known signed draw.
        let at_limit = deck.replace("r=1k", &format!("r={r}"));
        let wave = run(
            &at_limit,
            "sim",
            &["--probe", "v(out)", "--reltol", "1e-6"],
            0,
        );
        let limit = wave.lines().last().unwrap().split_once(',').unwrap().1;
        let u = (f64::from(r) - 1000.) / 30.;
        let estimate = |threads| {
            run(
                deck,
                "yield",
                &[
                    "--analysis",
                    "tran",
                    "--node",
                    "out",
                    "--vary",
                    "r=30",
                    if u > 0. { "--upper" } else { "--lower" },
                    limit,
                    "--samples",
                    "256",
                    "--target-sigma",
                    "1",
                    "--seed",
                    seed,
                    "--threads",
                    threads,
                    "--json",
                ],
                0,
            )
        };
        let report = estimate("4");
        if deck == charged && r == 1090 {
            assert_eq!(report, estimate("1"));
        }
        let doc = json::parse(&report);
        let s = &doc["summary"];
        assert!((s["mpp"].at(0) - u).abs() < 0.01, "{report}");
        assert!(
            (s["sigma_equiv"].number() - u.abs()).abs() < 0.05,
            "{report}"
        );
    }
}

#[test]
fn bad_inputs_and_failed_spice_evaluations_withhold_the_certificate() {
    let reject = |extra: &[&str], code, message: &str| {
        let mut args = vec!["--node", "out", "--json"];
        args.extend_from_slice(extra);
        let text = run(INVERTER, "yield", &args, code);
        let doc = json::parse(&text);
        assert_eq!(doc["status"].string(), "ERROR");
        assert!(doc["checks"].array().is_empty());
        assert!(!text.contains("\"p_fail\""), "{text}");
        assert!(
            doc["diagnostics"].array()[0]["message"]
                .string()
                .contains(message),
            "{text}"
        );
    };
    for bad in ["0", "-1", "NaN", "inf", "1e999", "6sigma"] {
        reject(
            &["--vary", "vt=20m", "--lower", "1.82", "--target-sigma", bad],
            2,
            "--target-sigma",
        );
    }
    reject(&["--lower", "1.82"], 2, "variation");
    reject(&["--vary", "vt=20m"], 2, "--lower");
    reject(&["--vary", "vt=20m", "--lower", "NaN"], 2, "--lower");
    reject(&["--vary", "vt=20m", "--upper", "inf"], 2, "--upper");
    reject(
        &["--vary", "vt=20m", "--lower", "2", "--upper", "1"],
        2,
        "--lower",
    );
    reject(&["--vary", "vt=0", "--lower", "1.82"], 2, "--vary");
    reject(&["--vary", "vt=NaN", "--lower", "1.82"], 2, "--vary");
    reject(
        &[
            "--vary",
            "vt=20m",
            "--lognormal",
            "VT=0.1",
            "--lower",
            "1.82",
        ],
        2,
        "duplicate variation",
    );
    reject(
        &["--vary", "vt=20m", "--lower", "1.82", "--threads", "0"],
        2,
        "--threads",
    );
    reject(
        &["--vary", "vt=20m", "--lower", "1.82", "--samples", "0"],
        2,
        "--samples",
    );
    reject(&["--unknown"], 2, "unknown option");
    reject(
        &["--vary", "absent=20m", "--lower", "1.82"],
        3,
        "unknown SPICE parameter",
    );
    reject(
        &["--vary", "vt=20m", "--lower", "1.9"],
        4,
        "strictly safe nominal",
    );
    reject(
        &["--vary", "vt=20m", "--lower", "1.82", "--samples", "16"],
        4,
        "low_ess",
    );
    // The negative axis start already makes this device invalid.
    reject(&["--vary", "width=250n", "--upper", "1.95"], 4, "MOS1 w");
    // All starts through -6 sigma have positive width. Some importance
    // draws around the -4 sigma MPP cross zero, invalidating the estimate.
    reject(
        &["--vary", "width=150n", "--upper", "1.95"],
        4,
        "SPICE importance sampling failed",
    );

    // Split the 1k load so the two coupled nodes keep scalar DC recovery
    // from solving the inverter after Newton reaches its iteration limit.
    let nonconvergent = INVERTER.replace(".options", ".options itl1=1").replace(
        "Rload rail out 1k",
        "Rload rail mid 500\nRsplit mid out 500",
    );
    let text = run(
        &nonconvergent,
        "yield",
        &[
            "--node", "out", "--vary", "vt=20m", "--lower", "1.82", "--json",
        ],
        4,
    );
    assert!(text.contains("Newton iteration limit"), "{text}");
    assert!(!text.contains("\"p_fail\""));
    assert!(json::parse(&text)["checks"].array().is_empty());
}
