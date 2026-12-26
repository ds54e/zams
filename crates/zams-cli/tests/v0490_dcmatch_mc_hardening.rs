//! Exercise the public commands, including ordered publication of failed trials.
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{fs, process::Command};

const DC: &[&str] = &["mismatch", "dc"];
const MC: &[&str] = &["mc"];
const RAILS: &str = "two rails\nV1 in 0 1\nV2 out 0 2\n.end";
const VARIED: &str = "two rails\nV1 in 0 1\nV2 out 0 {agauss(2,0.2,1)}\n.end";

// Keep paths identical across both invocations, including in trial diagnostics.
fn run(deck: &str, command: &[&str], args: &[&str], code: i32) -> (String, String) {
    let dir = test_dir::create("dcmatch-mc");
    let name = if deck.starts_with("simulator") {
        "dut.scs"
    } else {
        "dut.sp"
    };
    fs::write(dir.join(name), deck).unwrap();
    let invoke = |threads| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(command)
            .args(["--netlist", name, "--threads", threads])
            .args(args)
            .output()
            .unwrap()
    };
    let serial = invoke("1");
    let parallel = invoke("4");
    fs::remove_dir_all(dir).unwrap();
    for output in [&serial, &parallel] {
        assert_eq!(
            output.status.code(),
            Some(code),
            "{command:?} {args:?}: {output:?}"
        );
    }
    assert_eq!(serial.stdout, parallel.stdout, "{args:?}");
    assert_eq!(serial.stderr, parallel.stderr, "{args:?}");
    let err = String::from_utf8(serial.stderr).unwrap();
    assert!(!err.contains("panicked"), "{err}");
    (String::from_utf8(serial.stdout).unwrap(), err)
}

fn reject(deck: &str, command: &[&str], args: &[&str], code: i32, reason: &str) {
    let (out, err) = run(deck, command, args, code);
    assert!(
        out.is_empty() && err.contains(reason),
        "{args:?}: {out} {err}"
    );
}

fn tables(deck: &str, command: &[&str], args: &[&str], code: i32) -> (String, Json) {
    let csv = run(deck, command, args, code).0;
    let json = run(deck, command, &[args, &["--format", "json"]].concat(), code).0;
    let table = json::parse(&json);
    let width = table["columns"].array().len();
    let rows = table["rows"].array();
    assert_eq!(rows.len() + 1, csv.lines().count());
    for row in rows {
        assert_eq!(row.array().len(), width);
        for value in row.array() {
            if let Json::Number(v) = value {
                assert!(v.is_finite(), "{json}");
            }
        }
    }
    (csv, table)
}

fn field<'a>(table: &'a Json, name: &str) -> &'a Json {
    let index = table["columns"]
        .array()
        .iter()
        .position(|v| v.string() == name)
        .unwrap();
    &table["rows"].array()[0].array()[index]
}

const PELGROM: &str = "simulator lang=spectre
parameters avt=2 w=4 l=1
statistics { mismatch { vary vt dist=gauss std=avt/sqrt(w*l) } }
subckt device (d) vt=0
offset (d 0) vsource dc=vt
ends
leg (out) device
spread out 0 dcmatch
";

#[test]
fn pelgrom_width_and_area_are_checked_before_projection() {
    let (_, valid) = tables(PELGROM, DC, &["--h", "1"], 0);
    assert_eq!(field(&valid, "sigma").number(), 1.);
    for (from, to, reason) in [
        ("avt=2", "avt=-1", "negative statistical width"),
        ("avt=2", "avt=1e999", "non-finite"),
        ("avt=2", "avt=NaN", "nan"),
        ("w=4", "w=Inf", "inf"),
        ("w=4", "w=0", "non-finite"),
        ("l=1", "l=-1", "non-finite"),
    ] {
        reject(&PELGROM.replace(from, to), DC, &[], 3, reason);
    }
    let zero = PELGROM.replace("avt=2", "avt=0");
    let (csv, _) = tables(&zero, DC, &[], 0);
    assert!(csv.ends_with("\"mismatch.leg.vt\",0,0,0,0,0\n"));
    let (_, rank) = tables(&zero, DC, &["--probe", "rank(vt,tt,0,8,v(out))"], 0);
    assert_eq!(field(&rank, "reason").string(), "zero adjoint variance");
    assert!(matches!(field(&rank, "signed_share"), Json::Null));
}

#[test]
fn perfect_correlation_preserves_opposite_slopes_and_stable_zero_shares() {
    let deck = "simulator lang=spectre
statistics { mismatch { vary r dist=gauss std=1 } correlate dev=[bot top] cc=1 }
subckt rc (p n) r=0
load (p n) resistor r=1000+10*r
ends
bias (in 0) vsource dc=1
top (in out) rc
bot (out 0) rc
tap out 0 dcmatch
";
    let (csv, _) = tables(deck, DC, &["--h", "1", "--top-k", "2"], 0);
    assert!(csv
        .ends_with("\"mismatch.bot.r\",0.5,0,0,0.0025,0\n\"mismatch.top.r\",0.5,0,0,-0.0025,0\n"));
    let (_, first) = tables(deck, DC, &["--h", "1", "--top-k", "1"], 0);
    assert_eq!(field(&first, "draw").string(), "mismatch.bot.r");
}

#[test]
fn invalid_probes_precede_perturbation_errors() {
    let bad_side = "bad negative side\n.param z=agauss(0,1,1)\nV1 a 0 {sqrt(z)}\n.end";
    reject(bad_side, DC, &[], 3, "requires --probe");
    for (probe, reason) in [
        ("v()", "node name"),
        ("v(a,)", "reference node name"),
        ("v(a,b,c)", "one or two nodes"),
        ("i(V1,V2)", "exactly one branch"),
        ("i(missing)", "unknown probe"),
        ("v(missing)", "unknown probe"),
        ("v(a,missing)", "unknown probe"),
        ("rank(bad)", "expected rank"),
    ] {
        reject(bad_side, DC, &["--probe", probe], 3, reason);
    }
    reject(bad_side, DC, &["--probe", "v(a)"], 3, "mismatch draw");
    // The nominal model has no installed descriptor. A perturbation that
    // changes the selected bin must still identify the offending draw.
    let binned = "bin change
.param z=agauss(0,1,1)
V1 in 0 1
.model n.1 mos4 wmin=0 wmax=1 lmin=0 lmax=2
.model n.2 mos4 wmin=1 wmax=2 lmin=0 lmax=2
Mdev out in 0 0 n w={1+z} l=1
.end";
    reject(binned, DC, &["--probe", "v(out)"], 3, "model bin");
    reject(
        RAILS,
        DC,
        &["--probe", "v(in)"],
        3,
        "no statistical draw sites",
    );
    for (h, reason) in [
        ("0", "positive"),
        ("-1", "positive"),
        ("NaN", "finite"),
        ("inf", "finite"),
        ("1e999", "finite"),
    ] {
        reject(PELGROM, DC, &["--h", h], 3, reason);
    }
}

#[test]
fn malformed_rank_references_keep_the_unranked_contract() {
    for (args, reason) in [
        ("NaN,8,v(out)", "invalid campaign sigma"),
        ("-1,8,v(out)", "invalid campaign sigma"),
        ("0,0,v(out)", "run count"),
        ("1,8,v(missing)", "unknown probe"),
    ] {
        let probe = format!("rank(vt,tt,{args})");
        let (_, rank) = tables(PELGROM, DC, &["--probe", &probe], 0);
        assert_eq!(field(&rank, "status").string(), "unranked");
        assert!(field(&rank, "reason").string().contains(reason));
        assert!(matches!(field(&rank, "device_path"), Json::Null));
    }
}

#[test]
fn finite_differences_survive_extreme_steps_and_reject_unrepresentable_outputs() {
    let linear = "linear\nV1 a 0 {agauss(0,0.25,1)}\n.end";
    let probe = ["--probe", "v(a)"];
    let (csv, _) = tables(linear, DC, &probe, 0);
    assert!(csv.ends_with("\"v1.[0]\",0,0.0625,0.25,0.25,0.0625\n"));
    assert_eq!(
        tables(linear, DC, &["--probe", "v(a)", "--h", "1e308"], 0).0,
        csv
    );
    let wide = linear.replace("0.25", "2");
    let (_, slope) = tables(&wide, DC, &["--probe", "v(a)", "--h", "7e307"], 0);
    assert_eq!(field(&slope, "sensitivity").number(), 2.);

    // A varying multiplier on the swept source forces paired solves.
    let paired = "paired
.param z=agauss(0,1,1)
I1 0 a {z*0.1}
R1 a 0 10
I2 b 0 0 m={if(z>0,1,2)}
R2 b 0 1
.dc I2 0 1 1
.end";
    let paired_at = |h| tables(paired, DC, &["--probe", "v(a)", "--h", h], 0).0;
    assert_eq!(paired_at("1e308"), paired_at("1"));
    let flat = paired.replace("{z*0.1}", "0");
    let (_, zero) = tables(&flat, DC, &["--probe", "v(a)", "--h", "1e-310"], 0);
    assert_eq!(field(&zero, "variance").number(), 0.);

    let huge = "flat\nI1 0 a {agauss(1e307,0,1)}\nR1 a 0 10\nI2 b 0 1e307\nR2 b 0 10\n.end";
    reject(huge, DC, &["--probe", "v(a,b)"], 4, "non-finite");
    reject(
        &linear.replace("0.25", "1e200"),
        DC,
        &probe,
        4,
        "non-finite",
    );
}

#[test]
fn draw_order_and_tied_device_ranks_are_stable_after_grouping() {
    let deck = "ties\nVz z 0 {agauss(0,5,1)}\nVa a 0 {agauss(0,3,1)+agauss(0,4,1)}\n.end";
    let (csv, _) = tables(deck, DC, &["--probe", "v(z,a)", "--h", "1"], 0);
    assert_eq!(
        csv,
        "draw,nominal,variance,sigma,sensitivity,contribution
\"va.[0]\",0,50,7.0710678118654755,-3,9
\"va.[1]\",0,50,7.0710678118654755,-4,16
\"vz.[0]\",0,50,7.0710678118654755,5,25
"
    );
    let rank = ["--probe", "rank(offset,ff,7,1000,v(z,a))", "--h", "1"];
    let (ranked, _) = tables(deck, DC, &rank, 0);
    assert!(ranked.ends_with("\"offset\",\"ff\",\"va\",0.5,0.5,5,\"ranked\",,,,\n\"offset\",\"ff\",\"vz\",0.5,1,5,\"ranked\",,,,\n"));
    let (_, first) = tables(deck, DC, &[&rank[..], &["--top-k", "1"]].concat(), 0);
    assert_eq!(first["rows"].array().len(), 1);
    assert_eq!(field(&first, "device_path").string(), "va");
    assert_eq!(field(&first, "signed_share").number(), 0.5);
    let (_, flat) = tables(deck, DC, &["--probe", "v(a,a)"], 0);
    for row in flat["rows"].array() {
        assert!((1..6).all(|i| row.at(i) == 0.));
    }
}

#[test]
fn mc_rejects_bad_counts_seeds_sources_and_bounds_without_rows() {
    for runs in [
        "0",
        "-1",
        "1.5",
        "1000001",
        "9007199254740993",
        "18446744073709551616",
    ] {
        reject(
            RAILS,
            MC,
            &["--probe", "v(in)", "--runs", runs],
            2,
            "--runs",
        );
    }
    let stepped = RAILS.replace(".end", ".temp 25 85\n.end");
    reject(
        &stepped,
        MC,
        &["--probe", "v(in)", "--runs", "500001"],
        3,
        "across corners",
    );
    let invalid = |args: &[&str], code, reason| {
        reject(
            RAILS,
            MC,
            &[&["--runs", "2", "--probe", "v(in)"][..], args].concat(),
            code,
            reason,
        );
    };
    for seed in ["-1", "3.5", "NaN", "18446744073709551616"] {
        invalid(&["--seed", seed, "--param-seed", "1"], 3, "--seed");
    }
    for (mean, sigma, flag) in [
        ("NaN", "1", "--mean"),
        ("1e999", "0", "--mean"),
        ("1", "-0.1", "--sigma"),
        ("1", "Inf", "--sigma"),
        ("1", "NaN", "--sigma"),
    ] {
        invalid(
            &["--source", "V1", "--mean", mean, "--sigma", sigma],
            3,
            flag,
        );
    }
    invalid(&["--source", "V1", "--mean", "1"], 3, "--sigma");
    invalid(&["--spec", "v(in) > 1e999"], 3, "--spec");
    invalid(&["--quantile", "1.2"], 2, "unknown option");
    for pct in ["-1", "100.01", "NaN", "Inf"] {
        invalid(
            &["--spec", "v(in) >= 0", "--min-yield", pct],
            2,
            "--min-yield",
        );
    }
}

#[test]
fn mc_requires_an_independent_source_but_accepts_its_spectre_alias() {
    let args = [
        "--runs", "2", "--probe", "v(in)", "--source", "temp", "--mean", "2", "--sigma", "0",
    ];
    for deck in [RAILS, VARIED] {
        reject(deck, MC, &args, 3, "independent source");
    }
    let deck = "simulator lang=spectre\ntemp (in 0) vsource dc=1\n";
    let (csv, _) = tables(deck, MC, &args, 0);
    assert_eq!(csv, "run,source_value,v(in)\n0,2,2\n1,2,2\n");
}

#[test]
fn mc_constant_source_preserves_signed_zero_and_maximum_seed() {
    let args = [
        "--runs",
        "1",
        "--probe",
        "v(out)",
        "--seed",
        "18446744073709551615",
        "--source",
        "V1",
        "--mean",
        "-0",
        "--sigma",
        "0",
    ];
    let (csv, _) = tables(RAILS, MC, &args, 0);
    assert_eq!(csv, "run,source_value,v(out)\n0,-0,2\n");
    let (csv, summary) = tables(
        RAILS,
        MC,
        &[&args[..], &["--report", "summary"]].concat(),
        0,
    );
    assert!(csv.ends_with("1,-0,0,-0,-0,-0,1,1,2,0,2,2,2,1,1,1,0,0,1\n"));
    assert!(field(&summary, "source_value_p50")
        .number()
        .is_sign_negative());
}

#[test]
fn mc_summary_preserves_probe_spec_and_corner_order_and_interpolates_quantiles() {
    let deck = "corners\n.param x=2\nV1 in 0 1\nV2 out 0 {x}\n.step param x list 2 1\n.end";
    let args = [
        "--runs",
        "5",
        "--seed",
        "42",
        "--probe",
        "v(out),v(in)",
        "--source",
        "V1",
        "--mean",
        "1",
        "--sigma",
        "0.1",
    ];
    let (_, trials) = tables(deck, MC, &args, 0);
    let rows = trials["rows"].array();
    assert_eq!(rows.len(), 10);
    let mut draws = Vec::new();
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.at(0), if i < 5 { 2. } else { 1. });
        assert_eq!(row.at(1), (i % 5) as f64);
        assert_eq!(row.at(2), row.at(4));
        assert_eq!(row.at(3), row.at(0));
        if i < 5 {
            draws.push(row.at(2));
        } else {
            assert_eq!(row.at(2), draws[i - 5]);
        }
    }
    let specs = ["--spec", "v(in) > 1", "--spec", "v(out) >= 2"];
    let (csv, summary) = tables(deck, MC, &[&args[..], &specs].concat(), 0);
    let header = csv.lines().next().unwrap();
    assert!(header.starts_with("x,source_value_count,source_value_mean,source_value_std,source_value_p05,source_value_p50,source_value_p95,source_value_finite_fraction,v(out)_count"));
    assert!(header.contains("v(out)_finite_fraction,v(in)_count"));
    assert!(header.ends_with("spec_1_passed,spec_1_yield,spec_2_passed,spec_2_yield,passed,yield"));
    draws.sort_by(f64::total_cmp);
    for (suffix, expected) in [
        ("p05", draws[0] + 0.2 * (draws[1] - draws[0])),
        ("p50", draws[2]),
        ("p95", draws[3] + 0.8 * (draws[4] - draws[3])),
    ] {
        assert_eq!(
            field(&summary, &format!("v(in)_{suffix}")).number(),
            expected
        );
    }
    assert_eq!(summary["rows"].array().len(), 2);
    assert!(csv.lines().nth(1).unwrap().ends_with(",3,0.6,5,1,3,0.6"));
    assert!(csv.lines().nth(2).unwrap().ends_with(",3,0.6,0,0,0,0"));
}

#[test]
fn source_overflow_is_one_failed_trial_on_both_fixed_and_rebuilt_decks() {
    // Seed 23 overflows only draw 1. The remaining four draws fit even in the solver.
    let args = [
        "--runs", "5", "--seed", "23", "--probe", "v(in)", "--source", "V1", "--mean", "0",
        "--sigma", "1e308",
    ];
    for deck in [RAILS, VARIED] {
        let dc = [&args[..], &["--analysis", "dc"]].concat();
        let (csv, table) = tables(deck, MC, &dc, 4);
        assert_eq!(csv.lines().nth(2), Some("1,,failed,"));
        let rows = table["rows"].array();
        assert_eq!(rows.len(), 5);
        for (i, row) in rows.iter().enumerate() {
            assert_eq!(row.at(0), i as f64);
            if i == 1 {
                assert!(matches!(row.array()[1], Json::Null));
                assert_eq!(row.array()[2].string(), "failed");
                assert!(matches!(row.array()[3], Json::Null));
            } else {
                assert_eq!(row.array()[2].string(), "ok");
                assert_eq!(row.at(1), row.at(3));
            }
        }
        let (op, errors) = run(deck, MC, &args, 4);
        assert_eq!(op.lines().nth(2), Some("1,,"));
        assert!(errors.contains("MC solver failures: 1"));
        let (_, summary) = tables(
            deck,
            MC,
            &[&dc[..], &["--spec", "v(in) < 1e308"]].concat(),
            4,
        );
        for (name, value) in [
            ("source_value_count", 4.),
            ("v(in)_count", 4.),
            ("trials", 5.),
            ("solver_failures", 1.),
            ("converged", 4.),
            ("unresolved", 0.),
            ("finite_fraction", 0.8),
            ("passed", 4.),
            ("yield", 0.8),
        ] {
            assert_eq!(field(&summary, name).number(), value, "{name}");
        }
        for suffix in ["mean", "std", "p05", "p50", "p95"] {
            assert_eq!(
                field(&summary, &format!("source_value_{suffix}")).number(),
                field(&summary, &format!("v(in)_{suffix}")).number()
            );
        }
    }
}

#[test]
fn multiplied_source_overflow_leaves_empty_statistics_and_zero_yield() {
    let deck = VARIED.replace("V1 in 0 1", "I1 0 in 0 m=2\nR1 in 0 1");
    let args = [
        "--runs",
        "3",
        "--analysis",
        "dc",
        "--probe",
        "v(out)",
        "--source",
        "I1",
        "--mean",
        "1e308",
        "--sigma",
        "0",
    ];
    let (csv, _) = tables(&deck, MC, &args, 4);
    assert_eq!(csv.matches(",failed,").count(), 3);
    let (_, summary) = tables(
        &deck,
        MC,
        &[&args[..], &["--spec", "v(out) > 0"]].concat(),
        4,
    );
    assert_eq!(field(&summary, "source_value_count").number(), 3.);
    assert_eq!(field(&summary, "solver_failures").number(), 3.);
    for name in [
        "v(out)_count",
        "converged",
        "unresolved",
        "finite_fraction",
        "yield",
    ] {
        assert_eq!(field(&summary, name).number(), 0.);
    }
    for name in ["mean", "std", "p05", "p50", "p95"] {
        assert!(matches!(
            field(&summary, &format!("v(out)_{name}")),
            Json::Null
        ));
    }
}

#[test]
fn overflowing_differential_measurements_cannot_enter_summary_moments() {
    let deck = "finite nodes
I1 0 a 1e307
R1 a 0 10
I2 b 0 1e307
R2 b 0 10
.meas dc level find v(a,b) at=0
.end";
    let args = ["--runs", "3", "--analysis", "dc"];
    let (csv, _) = tables(deck, MC, &args, 4);
    assert_eq!(csv, "run,status,level\n0,failed,\n1,failed,\n2,failed,\n");
    let (csv, summary) = tables(deck, MC, &[&args[..], &["--report", "summary"]].concat(), 4);
    assert!(csv.ends_with("0,,,,,,0,3,0,0,3,0\n"));
    assert!(matches!(field(&summary, "level_mean"), Json::Null));
    assert!(matches!(field(&summary, "level_p95"), Json::Null));
}

#[test]
fn conditional_draws_distinguish_binding_failures_from_missing_measurements() {
    let deck = "conditional
.param z=agauss(0,1,1)
V1 in 0 {z}
.if z > -0.5
Vtap tap 0 2
.endif
.if z >= 0
.meas dc pick find v(tap) at=0
.endif
.end";
    let args = [
        "--runs",
        "11",
        "--analysis",
        "dc",
        "--probe",
        "v(in),v(tap)",
        "--seed",
        "123",
    ];
    let (full, _) = tables(deck, MC, &args, 5);
    assert_eq!(full.matches(",failed,,,").count(), 6);
    assert_eq!(full.matches(",unresolved,").count(), 2);
    let specs = [
        "--spec",
        "v(tap) > 0",
        "--spec",
        "pick < 5",
        "--min-yield",
        "100",
    ];
    let args = [&args[..], &specs].concat();
    let (_, summary) = tables(deck, MC, &args, 4);
    for (name, value) in [
        ("trials", 11.),
        ("solver_failures", 6.),
        ("converged", 5.),
        ("unresolved", 2.),
        ("finite_fraction", 3. / 11.),
        ("spec_1_passed", 5.),
        ("spec_2_passed", 3.),
        ("yield", 3. / 11.),
    ] {
        assert_eq!(field(&summary, name).number(), value, "{name}");
    }
    let (envelope, errors) = run(deck, MC, &[&args[..], &["--json"]].concat(), 4);
    assert_eq!(json::parse(&envelope)["exit_code"].number(), 4.);
    assert!(errors.contains("MC solver failures: 6"));
}
