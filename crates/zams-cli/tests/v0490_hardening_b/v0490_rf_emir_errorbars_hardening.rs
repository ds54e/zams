//! Adversarial inputs and byte parity for RF, wire checks and measurement bounds.
#[path = "../support/variation.rs"]
mod support;

use std::fs;
use support::{
    json::{parse, Json},
    Fixture,
};
use zams_cli::error_bars::{grade_bilateral, LadderConfig, Limit, Spec};

const RF: &str = "Attenuator
P1 in 0 50
R1 in out 50
P2 out 0 50
R2 out 0 100
.hb 1meg 3
.sp LIN 3 1meg 3meg
.end
";
const DIVIDER: &str = "DC divider
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.tran 1n 4n
.meas tran vo FIND v(out) AT=3n
.end
";

fn reject(f: &Fixture, args: &[&str], code: i32, reason: &str) {
    let text = f.run(&[args, &["--json"]].concat(), code);
    let doc = parse(&text);
    assert_eq!(doc["status"].string(), "ERROR", "{text}");
    assert!(doc["runs"].array().is_empty(), "{text}");
    assert!(
        doc["diagnostics"].array()[0]["message"]
            .string()
            .contains(reason),
        "{text}"
    );
}

fn parity(f: &Fixture, args: &[&str], code: i32) -> String {
    let run = |n| f.run(&[args, &["--threads", n]].concat(), code);
    let one = run("1");
    let four = run("4");
    if args.contains(&"--json") {
        // The result/3 envelope records the worker budget. No other byte may change.
        assert_eq!(parse(&one)["provenance"]["threads"].number(), 1.);
        assert_eq!(
            parse(&four)["provenance"]["threads"].number(),
            if args[0] == "mc" { 1. } else { 4. }
        );
        assert_eq!(one, crate::wave_a::result::serial_provenance(&four));
    } else {
        assert_eq!(four, one);
    }
    one
}

#[test]
fn rf_rejects_bad_tones_harmonics_and_nonadvancing_power_sweeps() {
    let f = Fixture::new(RF);
    let rf = ["rf", "test.sp", "--engine", "hb"];
    let sweep = [&rf[..], &["--p1db", "--rs", "50", "--rl", "50"]].concat();
    for (flag, value, reason) in [
        ("--f1", "0", "positive"),
        ("--fund", "-1", "positive"),
        ("--ip3", "0", "positive"),
        ("--ip3", "-1", "positive"),
        ("--ip3", "2meg", "distinct"),
        ("--f1", "NaN", "non-finite"),
        ("--harmonics", "0", "1 through 31"),
        ("--harmonics", "32", "1 through 31"),
        ("--harmonics", "1.5", "invalid digit"),
        ("--stop-dbm", "-51", "increasing"),
        ("--step-db", "0", "positive step"),
        ("--step-db", "1e-300", "positive step"),
        ("--start-dbm", "NaN", "finite number"),
        ("--stop-dbm", "Inf", "finite number"),
        ("--step-db", "-inf", "finite number"),
    ] {
        reject(&f, &[&sweep[..], &[flag, value]].concat(), 3, reason);
    }
    reject(
        &f,
        &[&rf[..], &["--harmonics"]].concat(),
        2,
        "missing value",
    );
    reject(
        &f,
        &[&rf[..], &["--hot-s", "--pin-dbm", "NaN"]].concat(),
        3,
        "finite number",
    );
}

#[test]
fn rf_checks_the_card_before_binding_a_malformed_port_or_grid() {
    for (old, new, reason) in [
        ("in 0 50", "(in, ,0) 50", "two port terminals"),
        ("in 0 50", "(in 0,) 50", "two port terminals"),
        ("in 0 50", "in,,0 50", "two port terminals"),
        ("in 0 50", "in 0 z0=1e308 dc=1e-50", "RF reference"),
        (".hb 1meg 3", ".hb 1meg 0", "positive integer"),
        (".hb 1meg 3", ".hb 1e-320 2", "period"),
        (".hb 1meg 3", ".hb 1e307 3", "angular frequency"),
    ] {
        let f = Fixture::new(&RF.replace(old, new));
        reject(
            &f,
            &["rf", "test.sp", "--engine", "hb", "--load-pull"],
            3,
            reason,
        );
    }
    let biased = Fixture::new(&RF.replace("P1 in 0 50", "P1 in 0 z0=50 dc=1e-50"));
    reject(
        &biased,
        &[
            "rf",
            "test.sp",
            "--engine",
            "hb",
            "--load-pull",
            "--rs",
            "1e308",
        ],
        3,
        "RF reference",
    );
    let f = Fixture::new(RF);
    reject(&f, &["sp", "test.sp", "--start", "1e-320"], 3, "subnormal");
    reject(
        &f,
        &[
            "sp", "test.sp", "--start", "2k", "--stop", "1k", "--points", "2",
        ],
        3,
        "below start",
    );
}

#[test]
fn rf_load_pull_preserves_port_syntax_and_sweep_order() {
    let args = [
        "rf",
        "test.sp",
        "--engine",
        "hb",
        "--load-pull",
        "0;0.2",
        "--pin-dbm",
        "-20",
        "--temp",
        "20,30",
        "--json",
    ];
    let table = parity(&Fixture::new(RF), &args, 0);
    for port in ["P1 (in, 0) z0=50", "P1 in, 0 z0={max(20,50)}"] {
        let grouped = Fixture::new(&RF.replace("P1 in 0 50", port));
        assert_eq!(
            grouped.run(&[&args[..], &["--threads", "1"]].concat(), 0),
            table
        );
    }
    let doc = support::json::sweep_table(&table);
    let rows = doc["rows"].array();
    assert_eq!(rows.len(), 4);
    assert_eq!(
        (rows[0].at(0), rows[1].at(1), rows[2].at(0)),
        (20., 0.2, 30.)
    );
    assert!((rows[0].at(3) - 2.5e-6).abs() < 1e-18);
}

const WIRE: &[&str] = &[
    "emir",
    "test.sp",
    "--dspf",
    "r.dspf",
    "--limits",
    "metal.toml",
];
const RULE: &str = "avg=\"2 mA/um\"\nrms=\"2000 A/m\"\npeak=\"0.005 A/um\"\n";

fn supply() -> Fixture {
    let f = Fixture::new(
        "Supply\nVpad pad 0 1\nIx x vss 1m\nIy y vss 2m\nRreturn vss 0 2\n.tran 1n 5n\n.end\n",
    );
    fs::write(
        f.0.join("r.dspf"),
        "R9 pad x 10 W=2u layer=M1\nR2 pad y 5 W=2u layer=M2\n",
    )
    .unwrap();
    fs::write(f.0.join("metal.toml"), format!("[M2]\n{RULE}[m1]\n{RULE}")).unwrap();
    f
}

#[test]
fn emir_rejects_empty_rail_names_and_invalid_layer_rules() {
    let f = supply();
    for (args, code, message) in [
        (&["--pad", ""][..], 2, "empty"),
        (&["--pad", "  "], 2, "empty"),
        (&["--pad", ",,"], 3, "unknown pad"),
        (&["--pad", "pad", "--ground", ""], 2, "empty"),
        (&["--pad", "pad", "--ground", "vss,"], 3, "unknown ground"),
        (&["--pad", "pad", "--rth-wire", "0"], 3, "thermal"),
        (&["--pad", "pad", "--tile-k", "-1"], 3, "nonnegative"),
    ] {
        reject(&f, &[WIRE, args].concat(), code, message);
    }
    let wire = [WIRE, &["--pad", "pad"]].concat();
    let file = f.0.join("metal.toml");
    for value in [
        "-1 A/m",
        "0 A/m",
        "NaN A/m",
        "inf A/m",
        "1e308 A/um",
        "1e-322 A/m",
        "1 mV",
    ] {
        fs::write(&file, format!("[M1]\navg=\"{value}\"")).unwrap();
        reject(&f, &wire, 3, "EM limit");
    }
    for rules in [
        "# no rules",
        "[M1]",
        "[M1]\npeak=\"1 A/m\"\n[m1]",
        "[M1]\nir_drop=\"2 mV\"",
    ] {
        fs::write(&file, rules).unwrap();
        reject(&f, &wire, 3, "EM limit");
    }
    fs::write(
        f.0.join("r.dspf"),
        "R9 pad x 10 W=2 layer=M1\nR2 pad y 5 W=1u layer=M2\n",
    )
    .unwrap();
    fs::write(file, "[M1]\npeak=\"1e308 A/m\"").unwrap();
    reject(&f, &wire, 3, "unrepresentable EM limit");
}

#[test]
fn emir_keeps_original_segments_and_sorted_checks_across_workers_and_rule_order() {
    let f = supply();
    let args = [WIRE, &["--pad", "pad", "--ground", "vss", "--json"]].concat();
    let pass = parity(&f, &args, 0);
    let doc = parse(&pass);
    let summary = &doc["summary"];
    assert_eq!(summary["ground_bounce_v"].number(), 0.006);
    let segments = summary["segments"].array();
    assert_eq!(segments[0]["segment_id"].string(), "R9");
    assert_eq!(segments[1]["segment_id"].string(), "R2");
    assert!((segments[0]["v_drop_v"].number() - 0.01).abs() < 1e-14);
    let file = f.0.join("metal.toml");
    fs::write(&file, format!("[M1]\n{RULE}[M2]\n{RULE}")).unwrap();
    assert_eq!(pass, f.run(&[&args[..], &["--threads", "1"]].concat(), 0));
    let low = "peak=\"1 A/m\"\navg=\"1 A/m\"\nrms=\"1 A/m\"\n";
    fs::write(&file, format!("[M2]\n{low}[M1]\n{low}")).unwrap();
    let fail = parse(&parity(&f, &args, 1));
    let checks: Vec<_> = fail["checks"]
        .array()
        .iter()
        .map(|c| c["name"].string())
        .collect();
    assert_eq!(
        checks,
        [
            "emir",
            "pad/R2.avg",
            "pad/R2.peak",
            "pad/R2.rms",
            "pad/R9.avg",
            "pad/R9.peak",
            "pad/R9.rms"
        ]
    );
    fs::write(&file, "[M1]\npeak=\"1 A/um\"").unwrap();
    let missing = parse(&parity(&f, &args, 5));
    assert_eq!(missing["status"].string(), "INCONCLUSIVE");
}

#[test]
fn incomplete_and_nonfinite_ladders_never_produce_a_verdict() {
    let cfg = LadderConfig::default();
    let spec = Spec {
        name: "vo".into(),
        limit: Limit::AtLeast(0.),
    };
    let single = grade_bilateral(&[1.], &cfg, &spec.limit, false);
    assert_eq!(single.exit_code, 5);
    assert_eq!(single.reason_code, "LADDER_DEPTH_INSUFFICIENT");
    for rungs in [
        &[][..],
        &[1., f64::NAN, 1., 1.],
        &[1., 1., 1., f64::INFINITY],
        &[f64::NEG_INFINITY, 1., 1., 1.],
        // All readings are finite, but adding the uncertainty overflows.
        &[f64::MAX; 4],
        &[-f64::MAX; 4],
    ] {
        let out = grade_bilateral(rungs, &cfg, &spec.limit, false);
        assert_eq!((out.exit_code, out.reason_code), (4, "LADDER_DIVERGED"));
        assert!(out.status.is_none() && out.spread.is_none());
        let entry = parse(&out.json(&spec, &cfg, rungs));
        for field in ["lo", "hi", "floor", "margin", "estimator"] {
            assert!(matches!(entry[field], Json::Null), "{entry:?}");
        }
    }
}

#[test]
fn rejected_ladders_serialize_without_shift_wrap_or_nonfinite_numbers() {
    let spec = Spec {
        name: "vo".into(),
        limit: Limit::AtMost(2.),
    };
    let cfg = LadderConfig::default();
    let values = [1.; 66];
    let long = grade_bilateral(&values, &cfg, &spec.limit, false);
    assert_eq!(long.reason_code, "LADDER_DEPTH_EXCEEDED");
    let doc = parse(&long.json(&spec, &cfg, &values));
    let extra = &doc["rungs"].array()[64];
    assert!(matches!(extra["reltol"], Json::Null));
    assert!(matches!(extra["max_step"], Json::Null));
    assert_eq!(cfg.reltol_at(64), cfg.reltol0 / 2f64.powi(64));
    assert_eq!(cfg.max_step_at(usize::MAX), 0.);
    for bad in [
        LadderConfig {
            reltol0: f64::NAN,
            max_step0: f64::INFINITY,
            ..cfg
        },
        LadderConfig {
            reltol0: f64::from_bits(1),
            ..cfg
        },
        LadderConfig {
            max_step0: f64::from_bits(1),
            ..cfg
        },
    ] {
        let out = grade_bilateral(&values[..4], &bad, &spec.limit, false);
        assert_eq!(out.reason_code, "LADDER_CONFIG_INVALID");
        parse(&out.json(&spec, &bad, &values[..4]));
    }
}

#[test]
fn constant_error_bars_keep_the_bracket_floor_and_exact_json() {
    let f = Fixture::new(DIVIDER);
    let args = ["sim", "test.sp", "--error-bars", "vo <= 1", "--json"];
    let text = parity(&f, &args, 0);
    assert!(text.contains(r#""value":5e-1,"lo":4.9999375e-1,"hi":5.0000625e-1,"floor":6.25e-6,"margin":4.9999375e-1,"estimator":"bracket""#));
    let doc = parse(&text);
    let rungs = doc["runs"].array()[0]["error_bars"].array()[0]["rungs"].array();
    assert_eq!(rungs.len(), 4);
    assert!(rungs.iter().all(|r| r["value"].number() == 0.5));
}

#[test]
fn richardson_rounding_and_inclusive_edges_are_stable() {
    let values = [0., 1., 1.25, 1.3125];
    let cfg = LadderConfig::default();
    let grade = |hi| grade_bilateral(&values, &cfg, &Limit::AtMost(hi), false);
    let spread = grade(2.).spread.unwrap();
    assert!(spread.richardson_used && spread.converged);
    assert_eq!(spread.lo, 1.3125 - spread.floor);
    // The correction is 1/48. Round the extrapolate (4/3) before adding it again.
    assert_eq!(spread.hi, 4. / 3. + 1. / 48. + spread.floor);
    assert_eq!(grade(spread.hi).exit_code, 0);
    assert_eq!(grade(spread.hi.next_down()).exit_code, 5);
}

#[test]
fn mc_quantiles_handle_empty_singleton_and_constant_columns() {
    let f = Fixture::new(DIVIDER);
    let args = [
        "mc",
        "test.sp",
        "--analysis",
        "tran",
        "--report",
        "summary",
        "--seed",
        "19",
        "--runs",
    ];
    reject(&f, &[&args[..], &["0"]].concat(), 2, "positive");
    for count in ["1", "9"] {
        let text = parity(&f, &[&args[..], &[count, "--json"]].concat(), 0);
        let doc = parse(&text);
        let row = &doc.table()["rows"].array()[0];
        assert_eq!(row.at(0), count.parse::<f64>().unwrap());
        assert_eq!(row.at(2), 0.);
        assert_eq!([row.at(3), row.at(4), row.at(5)], [0.5; 3]);
    }
    let pole = Fixture::new(&DIVIDER.replace(".end", ".meas tran bad PARAM='1/(vo-vo)'\n.end"));
    let text = parity(&pole, &[&args[..], &["3", "--json"]].concat(), 4);
    let doc = parse(&text);
    let row = doc.table()["rows"].array()[0].array();
    assert_eq!(row[7].number(), 0.);
    assert!(row[8..13].iter().all(|v| matches!(v, Json::Null)));
    let doc = parse(&parity(
        &pole,
        &["sim", "test.sp", "--error-bars", "bad <= 1", "--json"],
        4,
    ));
    let bar = &doc["runs"].array()[0]["error_bars"].array()[0];
    assert_eq!(bar["reason"].string(), "LADDER_DIVERGED");
    assert!(matches!(bar["estimator"], Json::Null));
}

#[test]
fn seeded_quantiles_interpolate_in_rank_order_across_workers() {
    let f = Fixture::new(DIVIDER);
    let args = [
        "mc",
        "test.sp",
        "--analysis",
        "tran",
        "--runs",
        "9",
        "--seed",
        "19",
        "--source",
        "V1",
        "--mean",
        "1",
        "--sigma",
        ".05",
        "--json",
    ];
    let samples = parse(&f.run(&[&args[..], &["--threads", "1"]].concat(), 0));
    let mut values: Vec<_> = samples.table()["rows"]
        .array()
        .iter()
        .map(|r| r.at(3))
        .collect();
    values.sort_by(f64::total_cmp);
    assert!(values[0] < values[8]);
    let summary = parse(&parity(
        &f,
        &[&args[..], &["--report", "summary"]].concat(),
        0,
    ));
    let row = &summary.table()["rows"].array()[0];
    // Nine observations put the three type-7 ranks at 0.4, 4 and 7.6.
    assert_eq!(row.at(10), values[0] + (values[1] - values[0]) * 0.4);
    assert_eq!(row.at(11), values[4]);
    assert_eq!(row.at(12), values[7] + (values[8] - values[7]) * 0.6);
}

#[test]
fn sequential_interval_checks_probability_bounds_and_report_bytes() {
    let f = Fixture::new(DIVIDER);
    let args = [
        "study",
        "mc",
        "--netlist",
        "test.sp",
        "--analysis",
        "dc",
        "--probe",
        "v(out)",
        "--seed",
        "19",
        "--spec",
        "v(out) < 1",
        "--auto-stop",
        "--min-yield",
        "0.9",
        "--runs",
        "64",
        "--alpha",
    ];
    for alpha in ["-0.1", "0", "1", "1.1", "NaN", "inf"] {
        reject(
            &f,
            &[&args[..], &[alpha, "--campaign", "bad"]].concat(),
            2,
            "--alpha",
        );
    }
    assert!(!f.0.join("bad").exists());
    for workers in ["1", "4"] {
        let text = f.run(
            &[
                &args[..],
                &[
                    "0.05",
                    "--campaign",
                    workers,
                    "--threads",
                    workers,
                    "--json",
                ],
            ]
            .concat(),
            0,
        );
        let doc = parse(&text);
        let point = &doc["summary"]["auto_stop"]["points"].array()[0];
        assert_eq!(point["ci_hi"].number(), 1.);
        assert!((point["ci_lo"].number() - 0.025_f64.powf(1. / 64.)).abs() < 1e-14);
    }
    assert_eq!(f.bytes("1/report.json"), f.bytes("4/report.json"));
}
