//! Exercise the public commands, including ordered publication of failed trials.

use crate::{
    json::{self, Json},
    test_dir,
};
use std::{fs, process::Command};

const DC: &[&str] = &["mismatch", "dc"];
const MC: &[&str] = &["mc"];
const RAILS: &str = "two rails\nV1 in 0 1\nV2 out 0 2\n.end";
const VARIED: &str = "two rails\nV1 in 0 1\nV2 out 0 {agauss(2,0.2,1)}\n.end";

fn run(deck: &str, command: &[&str], args: &[&str], code: i32) -> (String, String) {
    let workers: &[&str] = if command == ["mismatch", "ac"] {
        &["4", "8"]
    } else {
        &["4"]
    };
    run_parallel(deck, command, args, code, workers)
}

// Keep paths identical across invocations, including in trial diagnostics.
fn run_parallel(
    deck: &str,
    command: &[&str],
    args: &[&str],
    code: i32,
    workers: &[&str],
) -> (String, String) {
    let dir = test_dir::create("dcmatch-mc");
    let name = if deck.starts_with("simulator") {
        "dut.scs"
    } else {
        "dut.sp"
    };
    fs::write(dir.join(name), deck).unwrap();
    let invoke = |threads| {
        let mut output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(command)
            .args(["--netlist", name, "--threads", threads])
            .args(args)
            .output()
            .unwrap();
        assert_eq!(
            output.status.code(),
            Some(code),
            "{command:?} {args:?}: {output:?}"
        );
        if args.ends_with(&["-o", "full.json"]) {
            output.stdout = fs::read(dir.join("full.json")).unwrap();
        }
        if args.contains(&"--json") || args.ends_with(&["-o", "full.json"]) {
            let text = String::from_utf8(output.stdout).unwrap();
            output.stdout = crate::wave_a::result::serial_provenance(&text).into_bytes();
        }
        output
    };
    let serial = invoke("1");
    for &threads in workers {
        let parallel = invoke(threads);
        assert_eq!(serial.stdout, parallel.stdout, "{threads}T {args:?}");
        assert_eq!(serial.stderr, parallel.stderr, "{threads}T {args:?}");
    }
    fs::remove_dir_all(dir).unwrap();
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
    let json = run(deck, command, &[args, &["-o", "full.json"]].concat(), code).0;
    let table = json::sweep_table(&json);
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

#[test]
fn builtin_mos_threshold_matches_an_opposite_gate_shift() {
    let deck = "* common source
.param dv=agauss(0,10m,1)
.model mn nmos(level=1 vto={0.4+dv} kp=120u lambda=0.05)
Vdd dd 0 1.8
Vg g 0 0.8 ac 1
Rload dd out 5k
M1 out g 0 0 mn w=2u l=1u
.ac lin 1 1k 1k
.tran 1n 10n
.end";
    let gate = deck
        .replace("{0.4+dv}", "0.4")
        .replace("0.8 ac", "{0.8-dv} ac");
    for (mode, column) in [
        ("dc", "sensitivity"),
        ("ac", "sensitivity_real"),
        ("tran", "sensitivity"),
    ] {
        let slope = |circuit| {
            let (_, t) = tables(circuit, &["mismatch", mode], &["--probe", "v(out)"], 0);
            field(&t, column).number()
        };
        let value = slope(deck);
        assert!(
            value > 0. && (value - slope(&gate)).abs() < 1e-7,
            "{mode}: {value}"
        );
        if mode == "dc" {
            assert!((value - 0.00518213).abs() < 1e-8);
        }
    }

    // At fixed overdrive, KP and W/L multiply the same channel current.
    let fixed = deck.replace("{0.4+dv}", "0.4");
    let dc = |net: &str| {
        let (_, t) = tables(net, DC, &["--probe", "v(out)"], 0);
        field(&t, "sensitivity").number()
    };
    let width = dc(&fixed.replace("w=2u", "w={2u*(1+dv)}"));
    let length = dc(&fixed.replace("l=1u", "l={1u*(1+dv)}"));
    let kp = dc(&fixed.replace("kp=120u", "kp={120u*(1+dv)}"));
    assert!(width < 0. && (width + length).abs() < 1e-9 && (width - kp).abs() < 1e-9);
    // A shared draw must move both terms in the same pair of solves.
    assert!(dc(&gate.replace("vto=0.4", "vto={0.4-dv}")).abs() < 1e-9);
    let bjt = "* BJT\n.model np npn(bf={agauss(100,1,1)})\nV1 dd 0 5\n\
               R1 dd out 1k\nR2 dd b 500k\nQ1 out b 0 np\n.end";
    assert!(dc(bjt) < 0.);
}

#[test]
fn builtin_bsim4_mismatch_pairs_threshold_and_independent_load_draws() {
    let deck = "* common source
.model mn nmos(level=54 vth0={agauss(0.4,10m,1)})
Vdd dd 0 1.8
Vg g 0 0.8 ac 1
Rload dd out {agauss(5k,50,1)}
M1 out g 0 0 mn w=2u l=1u
.ac lin 1 1k 1k
.tran 1n 10n
.end";
    let probe = ["--probe", "v(out)"];
    for (mode, spread) in [("dc", "sigma"), ("ac", "rms"), ("tran", "sigma")] {
        let (_, t) = tables(deck, &["mismatch", mode], &probe, 0);
        assert_eq!(t["rows"].array().len(), 2);
        assert!(field(&t, spread).number() > 0.);
    }
    let ptf = deck.replace(".end", ".model q npn(tf=1p ptf=30)\nQ1 dd 0 0 q\n.end");
    let (_, paired) = tables(&ptf, &["mismatch", "ac"], &probe, 0);
    assert_eq!(paired["rows"].array().len(), 2);
    assert!(field(&paired, "rms").number() > 0.);
}

#[test]
fn builtin_bsim4_ac_mismatch_multiplier_matches_parallel_devices() {
    // Seven parallel loads and one threshold give eight independent
    // paired draws, enough to exercise all eight workers.
    let deck = "* common source
.model mn nmos(level=54 vth0={agauss(0.4,10m,1)})
Vdd dd 0 1.8
Vg g 0 0.8 ac 1
R1 dd out {agauss(35k,50,1)}
R2 dd out {agauss(35k,100,1)}
R3 dd out {agauss(35k,150,1)}
R4 dd out {agauss(35k,200,1)}
R5 dd out {agauss(35k,250,1)}
R6 dd out {agauss(35k,300,1)}
R7 dd out {agauss(35k,350,1)}
M1 out g 0 0 mn w=2u l=1u m=2
.ac dec 2 1k 1G
.end";
    let parallel = deck.replace(" m=2", "\nM2 out g 0 0 mn w=2u l=1u");
    let ac = |net| tables(net, &["mismatch", "ac"], &["--probe", "v(out)"], 0);
    // Both copies share the model draw. Compare every round-trip CSV
    // field across the two circuits as well as across worker counts.
    let (csv, table) = ac(deck);
    assert_eq!(table["rows"].array().len(), 13 * 8);
    assert!(field(&table, "rms").number() > 0.);
    assert_eq!(csv, ac(&parallel).0);
}

#[test]
fn diode_mismatch_keeps_noise_and_charge_draws_separate_from_dc_spread() {
    let deck = "biased diode
.param rr=agauss(1k,10,1)
.model d1 d is=1e-14 rs=1 cjo=1p kf='agauss(1e-15,1e-16,1)' af='agauss(1,.1,1)'
+ tt='agauss(1n,.1n,1)' fc='agauss(.5,.01,1)'
V1 in 0 1 AC 1
R1 in a {rr}
D1 a 0 d1
.ac lin 1 100meg 100meg
.end";
    let probe = ["--probe", "v(a)"];
    let (_, dc) = tables(deck, DC, &probe, 0);
    let rows = dc["rows"].array();
    assert_eq!(rows.len(), 5);
    for (row, key) in rows.iter().zip(["af", "fc", "kf", "tt"]) {
        assert_eq!(row.array()[0].string(), format!("d1.{key}.[0]"));
        assert_eq!((row.at(4), row.at(5)), (0., 0.));
    }
    assert!((rows[4].at(3) - 0.0002449901661).abs() < 1e-12);
    assert_eq!(rows[4].at(3), rows[4].at(4).abs());

    // At this forward bias both the depletion knee and transit time
    // affect the AC phasor, while KF and AF still have zero slopes.
    let (_, ac) = tables(deck, &["mismatch", "ac"], &probe, 0);
    let rows = ac["rows"].array();
    assert_eq!(rows.len(), 5);
    for (row, active) in rows.iter().zip([false, true, false, true]) {
        assert_eq!(row.at(4).hypot(row.at(5)) > 0., active);
    }
}

#[test]
fn resistor_mismatch_uses_effective_ohms_once() {
    let divider = include_str!("../../../../tests/fixtures/issues/0916/divider.sp");
    let probe = ["--probe", "v(out)"];
    let (_, dc) = tables(divider, DC, &probe, 0);
    let expected = 2000. * 2.5 / 2250_f64.powi(2);
    assert!((field(&dc, "sensitivity").number() + expected).abs() < 1e-12);
    let tone = divider.replace("DC 1 AC 1", "sin(0 1 1k)");
    let loop_deck = "loop
Rp p 0 {agauss(1k,10,1)} m=4
Rn n 0 1k
Cp p 0 1u
G1 p 0 n 0 8m
Vprobe p n 0
.stb Vprobe dec 20 1 100meg
.end";
    let hb = ["--probe", "v(out)", "--fund", "1k", "--harmonics", "3"];
    for (mode, deck, args) in [
        ("dc", divider, &probe[..]),
        ("ac", divider, &probe[..]),
        ("tran", divider, &probe[..]),
        ("hb", &tone, &hb[..]),
        ("stb", loop_deck, &["--probe", "Vprobe"][..]),
    ] {
        let explicit = deck.replace("} m=4", "/4}");
        let report = |net| run(net, &["mismatch", mode], args, 0).0;
        assert_eq!(report(deck), report(&explicit), "{mode}");
    }

    for (temp, scale) in [("125", 1.196), ("-40", 0.866)] {
        let deck = divider.replace("m=4", "tc1=2m");
        let (_, t) = tables(&deck, DC, &["--probe", "v(out)", "--temp", temp], 0);
        let sigma = 2000. * 10. * scale / (2000_f64 + 1000. * scale).powi(2);
        assert!((field(&t, "sigma").number() - sigma).abs() < 1e-12);
    }
}

#[test]
fn dc_temperature_rebinds_mismatch_at_each_bias() {
    let deck = include_str!("../../../../tests/fixtures/issues/1073/temperature.sp");
    let probe = ["--probe", "v(a)"];
    let (csv, t) = tables(deck, DC, &probe, 0);
    assert!(csv.starts_with("source_value,draw,"));
    let hot = &t["rows"].array()[1];
    assert_eq!(hot.at(0), 85.);
    assert!((hot.at(2) - 3000. / 4058.).abs() < 1e-12);
    assert!((hot.at(4) - 30. * 1058. / 4058_f64.powi(2)).abs() < 1e-12);

    let guarded = deck.replace(
        ".dc temp 27 85 58",
        ".step param x list 1 2\n.if (x==1)\n.dc temp 27 85 58\n.else\n.dc temp list 85 27\n.endif",
    );
    let (_, t) = tables(&guarded, DC, &probe, 0);
    let rows = t["rows"].array();
    assert_eq!(rows.len(), 4);
    assert_eq!(rows[1].at(3), hot.at(2));
    assert_eq!(rows[2].at(5), hot.at(4));
    assert_eq!(rows[3].at(3), 0.75);
    let resistor = deck.replace("temp 27 85 58", "R1 1k 2k 1k");
    let (_, t) = tables(&resistor, DC, &probe, 0);
    assert!((t["rows"].array()[1].at(2) - 0.6).abs() < 1e-12);

    // Rebuild both the nominal circuit and the draw loadings, including
    // model coefficients and a temperature-dependent statistical width.
    let model = deck
        .replace("1k tc1=1m", "rm 1k\n.model rm r(tc1=1m tc2=2u)")
        .replace("30,1", "temper,1")
        .replace("DC 1", "DC {1+0.001*(temper-27)}");
    let rows = |net: &str| {
        run(net, DC, &probe, 0)
            .0
            .split_once('\n')
            .unwrap()
            .1
            .to_owned()
    };
    for variant in [model, deck.replace("tc1=1m", "tc1=1m dtemp=20")] {
        assert_eq!(
            rows(&variant),
            rows(&variant.replace(".dc temp", ".temp").replace("85 58", "85"))
        );
    }

    for (axes, points) in [
        (
            "V1 1 2 1 temp 27 85 58",
            [(27., 1.), (27., 2.), (85., 1.), (85., 2.)],
        ),
        (
            "temp 27 85 58 V1 1 2 1",
            [(1., 27.), (1., 85.), (2., 27.), (2., 85.)],
        ),
    ] {
        let nested = deck.replace("temp 27 85 58", axes);
        let (csv, t) = tables(&nested, DC, &probe, 0);
        assert!(csv.starts_with("outer_value,inner_value,draw,"));
        assert_eq!(t["rows"].array().len(), points.len());
        for (row, (y, x)) in t["rows"].array().iter().zip(points) {
            assert_eq!((row.at(0), row.at(1)), (y, x));
            let (temp, bias) = if axes.starts_with("V1") {
                (y, x)
            } else {
                (x, y)
            };
            let r = 1000. + temp - 27.;
            assert!((row.at(3) - bias * 3000. / (3000. + r)).abs() < 1e-12);
            assert!((row.at(5) - bias * 30. * r / (3000. + r).powi(2)).abs() < 1e-12);
        }
    }
}

fn relative(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance * expected.abs(),
        "{actual:e} vs {expected:e}"
    );
}

#[test]
fn open_and_shorted_capacitors_keep_distinct_sensitivity_rows() {
    let deck = "parasitics
.param cpar=0
V1 a 0 AC 1 PWL(0 0 1n 1)
R1 a b 1k
R2 b 0 3k
C2 b 0 {cpar}
C3 b b 2p
C1 b 0 1p
.tran 10p 3n
.end";
    for args in [
        &["--probe", "v(b)", "--start", "100meg"][..],
        &["--probe", "tran(v(b))"],
        &["--probe", "tran(v(b),checkpoints=4)"],
    ] {
        let csv = run(deck, &["sens"], args, 0).0;
        // A shorted device still reports the per-copy card value.
        let parallel = deck.replace("C3 b b 2p", "C3 b b 2p m=3");
        assert_eq!(run(&parallel, &["sens"], args, 0).0, csv);
        let row = |name| {
            csv.lines()
                .find_map(|line| line.split_once(name))
                .unwrap()
                .1
                .split(',')
                .map(|v| v.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        let active = row("\"c1\",");
        let open = row("\"c2\",");
        let short = row("\"c3\",");
        assert_eq!([active[0], open[0], short[0]], [1e-12, 0., 2e-12]);
        assert_eq!(open[1..], active[1..]);
        assert!(short[1..].iter().all(|&d| d == 0.));
        if active.len() == 3 {
            // dH/dC = -j w R1 H^2 for this loaded divider.
            let wr = std::f64::consts::TAU * 1e8 * 1e3;
            let (a, b) = (4. / 3., wr * 1e-12);
            let scale = wr / (a * a + b * b).powi(2);
            relative(open[1], -2. * a * b * scale, 1e-12);
            relative(open[2], (b * b - a * a) * scale, 1e-12);
        } else {
            relative(open[1], -9.17972e10, 1e-5);
        }
    }
}

#[test]
fn spectre_controlled_gains_reach_both_transient_adjoints_and_ac_and_hb_draws() {
    for (name, source, expected) in [
        ("gx", "(o 0 i 0) vccs gm=1m", -914.4527464),
        ("ex", "(o 0 i 0) vcvs gain=1", 1.),
        ("fx", "(o 0) cccs probe=v1 gain=1", 0.9144527464),
        ("hx", "(o 0) ccvs probe=v1 rm=1k", -0.001),
    ] {
        let deck = format!(
            "simulator lang=spectre
v1 (i 0) vsource type=pulse val0=0 val1=1 delay=1u rise=1u fall=1u width=5u period=20u
ri (i 0) resistor r=1k
rl (o 0) resistor r=1k
cl (o 0) capacitor c=1n
{name} {source}
t1 tran stop=4u step=10n"
        );
        for probe in ["tran(v(o))", "tran(v(o),checkpoints=8)"] {
            let csv = run(&deck, &["sens"], &["--probe", probe], 0).0;
            let row = csv
                .lines()
                .find(|line| line.starts_with(&format!("\"{name}\",")))
                .unwrap();
            relative(
                row.rsplit(',').next().unwrap().parse().unwrap(),
                expected,
                1e-9,
            );
            if name == "fx" {
                let mixed = deck.replace(
                    &format!("{name} {source}\nt1 tran stop=4u step=10n"),
                    "simulator lang=spice\nFx o 0 v1 1\n.tran 10n 4u\n.end",
                );
                assert_eq!(csv, run(&mixed, &["sens"], &["--probe", probe], 0).0);
            }
        }
        let deck = format!(
            "simulator lang=spectre
parameters dv=0
statistics {{ mismatch {{ vary dv dist=gauss std=0.01 }} }}
subckt cell (i o)
v1 (i 0) vsource dc=0 mag=1
ri (i 0) resistor r=1k
{name} {source}*(1+dv)
ends cell
x1 (i o) cell
rl (o 0) resistor r=1k
cl (o 0) capacitor c=1n"
        );
        for (analysis, drive, flags, peak) in [
            ("ac", "dc=0 mag=1", &["--start", "1k"][..], 1.),
            (
                "hb",
                "type=sine ampl=1 freq=1k",
                &["--fund", "1k", "--harmonics", "3"],
                0.5,
            ),
        ] {
            let (_, result) = tables(
                &deck.replace("dc=0 mag=1", drive),
                &["mismatch", analysis],
                &[&["--probe", "v(o)"][..], flags].concat(),
                0,
            );
            let voltage_gain = matches!(name, "ex" | "hx");
            let attenuation = if voltage_gain {
                1.
            } else {
                1_f64.hypot(std::f64::consts::TAU * 1e-3)
            };
            relative(
                field(&result, "rms").number(),
                0.01 * peak / attenuation,
                1e-9,
            );
        }
    }
}

#[test]
fn issue_1591_embedded_spice_draws_match_standalone_device_values() {
    let args = ["--analysis", "ac", "--runs", "3", "--probe", "v(out)"];
    for device in [
        "C1 out 0 {1n*(1+agauss(0,0.01,1))}",
        "L1 out 0 {gauss(1m,0.01,1)}",
        "V2 out 0 AC {agauss(1,0.01,1)}",
        "I1 out 0 AC {agauss(1m,10u,1)}",
        "F1 out 0 V1 {gauss(1,0.01,1)}",
        "H1 out 0 V1 {agauss(500,5,1)}",
        "M1 out in 0 0 nm W={gauss(10u,0.01,1)} L=1u\n.model nm nmos level=1 vto=0.5 kp=100u",
    ] {
        let body = format!(
            "V1 in 0 DC 1 AC 1\nR1 in out 1k\nR2 out 0 1k\n{device}\n.ac lin 1 159155 159155\n.end"
        );
        let spice = run(&format!("random device\n{body}"), MC, &args, 0);
        for header in [
            "simulator lang=spice",
            "simulator lang=spectre\nr0 (nref 0) resistor r=2k\nsimulator lang=spice",
        ] {
            let embedded = run_parallel(&format!("{header}\n{body}"), MC, &args, 0, &["4", "8"]);
            assert_eq!(embedded, spice, "{device}");
        }
    }
}

#[test]
fn statistical_copy_counts_project_the_complete_draw() {
    let bias = "copy count
.param q=agauss(2,0.02,1)
Vcc vcc 0 5
Vin in 0 DC 0.7 AC 1
Rc vcc out 1k
Q1 out in 0 npn1 m={q}
.model npn1 npn(is=1e-16 bf=100)
.ac lin 1 1k 1k
.end";
    let probe = ["--probe", "v(out)"];
    let sigma = |deck: &str, kind: &str, column: &str| {
        let (_, t) = tables(deck, &["mismatch", kind], &probe, 0);
        field(&t, column).number()
    };
    let dc = sigma(bias, "dc", "sigma");
    relative(dc, 1.134059e-3, 1e-6);
    relative(sigma(bias, "ac", "sigma_mag"), 0.04384544, 1e-6);
    let ramp = bias
        .replace("DC 0.7 AC 1", "PWL(0 0 1n 0.8)")
        .replace(".ac lin 1 1k 1k", ".tran 1p 2n");
    let (_, crossing) = tables(
        &ramp,
        &["mismatch", "tran"],
        &["--probe", "v(out)", "--threshold", "4.9"],
        0,
    );
    // At fixed collector current dVbe = -Vt dM/M. The ramp rises at 0.8 V/ns.
    let vt = 1.380649e-23 * 300.15 / 1.602176634e-19;
    relative(
        field(&crossing, "sensitivity").number(),
        -vt * 0.01 / 0.8e9,
        1e-3,
    );
    // M and R each contribute one percent. A shared draw must add
    // coherently, an independent one in quadrature.
    for (value, factor) in [("{500*q}", 2.), ("{agauss(1k,10,1)}", 2_f64.sqrt())] {
        let deck = bias.replace("out 1k", &format!("out {value}"));
        relative(sigma(&deck, "dc", "sigma"), factor * dc, 1e-7);
    }
    let switch = "copies of a cell
.param q=agauss(2,0.02,1)
V1 in 0 1 AC 1
R1 in out 1k
X1 out in cell m={q}
.subckt cell a c
S1 a 0 c 0 sw
.ends
.model sw sw(vt=0.5 ron=1k)
.end";
    relative(sigma(switch, "dc", "sigma"), 0.02 / 9., 1e-8);
    let bare = switch.replace("X1 out in cell m={q}", "D1 out 0 m={q}");
    relative(sigma(&bare, "dc", "sigma"), 2.42459e-4, 1e-5);
    let line = "quarter wave
.param q=agauss(2,0.02,1)
V1 in 0 0 AC 1
R1 in a 50
X1 a out cell m={q}
.subckt cell a b
T1 a 0 b 0 z0=50 td=1n
.ends
RL out 0 50
.ac lin 1 250meg 250meg
.end";
    // |H| = q / (1 + q^2).
    relative(sigma(line, "ac", "sigma_mag"), 0.02 * 3. / 25., 1e-8);
    let jfet = "JFET
.param q=agauss(2,0.02,1)
Vdd vdd 0 5
Vin in 0 sin(-0.5 0.1 1k)
Rd vdd out 1k
J1 out in 0 nj m={q}
.model nj njf(vto=-1 beta=1m)
.end";
    relative(sigma(jfet, "dc", "sigma"), 5e-3, 1e-6);
    reject(
        jfet,
        &["mismatch", "hb"],
        &["--probe", "v(out)", "--fund", "1k", "--harmonics", "3"],
        3,
        "unsupported multiplier variation at j1",
    );
}

#[test]
fn coupled_winding_crossing_sigma_matches_the_equivalent_inductor_network() {
    let deck = "driven transformer
V1 a 0 PULSE(0 1 2n 1n 1n 50n 100n)
R1 a p {50*(1+agauss(0,0.05,1))}
L1 p 0 1u
L2 o 0 1u
K1 L1 L2 0.9
RL o 0 50
.option method=trbdf2
.tran 5p 5n
.end";
    let sigma = |deck: &str| {
        let (_, t) = tables(
            deck,
            &["mismatch", "tran"],
            &["--probe", "v(p)", "--threshold", "0.2"],
            0,
        );
        field(&t, "sigma").number()
    };
    let k = sigma(deck);
    // Difference the crossing at 49.5 and 50.5 ohms, scaled by sigma_R = 2.5 ohms.
    relative(k, 2.782e-13, 5e-4);
    let tee = deck.replace(
        "L1 p 0 1u\nL2 o 0 1u\nK1 L1 L2 0.9",
        "La p t 0.1u\nLb o t 0.1u\nLm t 0 0.9u",
    );
    relative(sigma(&tee), k, 1e-10);
    for coupling in ["0.01", "0.5", "1"] {
        assert!(sigma(&deck.replace("L2 0.9", &format!("L2 {coupling}"))) > 0.);
    }
}

#[test]
fn stiff_winding_delay_and_sigma_resolve_the_fast_differential_mode() {
    let deck = "fast differential mode
.param r={100+agauss(0,3,1)+agauss(0,4,1)}
V1 a 0 PWL(0 0 1n 0 1.001n 1)
R1 a p {r}
R2 o 0 {r}
L1 p 0 2n
L2 o 0 2n
K1 L1 L2 0.5
.option method=trbdf2
.tran 1n 2n
.end";
    let tee = deck.replace(
        "L1 p 0 2n\nL2 o 0 2n\nK1 L1 L2 0.5",
        "La p t 1n\nLb o t 1n\nLm t 0 1n",
    );
    // Equal loads isolate tau = (L - M)/R = 10 ps in v(p,o). After the
    // ramp, measured from its midpoint, v = exp(-t/tau) sinh(x)/x,
    // x = rise/(2 tau). Differentiate the half-height delay for sigma_R = 5.
    let tau = 10e-12;
    let x: f64 = 1e-12 / (2. * tau);
    let delay = tau * (2. * x.sinh() / x).ln();
    let sigma = 0.05 * (delay + tau * (1. - x / x.tanh()));
    let measure = |net: &str| {
        let args = [
            "--probe",
            "v(p,o)",
            "--threshold",
            "0.5",
            "--direction",
            "falling",
            "--trigger",
            "v(a)",
            "--trigger-direction",
            "rising",
            "-o",
            "full.json",
        ];
        let (output, _) = run_parallel(net, &["mismatch", "tran"], &args, 0, &["4", "8"]);
        let t = json::sweep_table(&output);
        let time = field(&t, "nominal").number();
        let spread = field(&t, "sigma").number();
        relative(time, delay, 1e-4);
        relative(spread, sigma, 1e-4);
        (time, spread)
    };
    // At 1.28 ns, dividing by 4096 lands exactly on tau/32. The two
    // resistance perturbations straddle this boundary.
    for step in ["1n", "1.28n"] {
        let run = |net: &str| measure(&net.replace(".tran 1n", &format!(".tran {step}")));
        let (time, spread) = run(deck);
        let (tee_time, tee_spread) = run(&tee);
        relative(tee_time, time, 1e-10);
        relative(tee_spread, spread, 1e-8);
    }
}

#[test]
fn spectre_controlled_gain_draws_match_dc_and_transient_sigmas() {
    for (cell, sigma) in [
        ("G1 (0 b a 0) vccs gm=1m*(1+dv)", 0.028),
        ("E1 (x 0 a 0) vcvs gain=1+dv\nR1 (x b) resistor r=1k", 0.028 / 3.),
        ("R1 (a x) resistor r=1k\nVs (x b) vsource dc=0\nF1 (0 b) cccs gain=0.5*(1+dv) probe=Vs", 0.000875),
        ("R2 (a x) resistor r=1k\nVs (x 0) vsource dc=0\nH1 (y 0) ccvs rm=1k*(1+dv) probe=Vs\nR1 (y b) resistor r=1k", 0.028 / 3.),
    ] {
        let deck = format!("simulator lang=spectre
parameters dv=0
statistics {{ mismatch {{ vary dv dist=gauss std=0.02 }} }}
subckt cell (a b)
{cell}
ends cell
V1 (in 0) vsource dc=0.7
X1 (in out) cell
R9 (out 0) resistor r=2k
t1 tran stop=10n step=1n");
        for mode in ["dc", "tran"] {
            let csv = run_parallel(&deck, &["mismatch", mode], &["--probe", "v(out)"], 0, &["4", "8"]).0;
            let row = csv.lines().find(|line| line.starts_with("\"mismatch.x1.dv\",")).unwrap();
            relative(row.split(',').nth(3).unwrap().parse().unwrap(), sigma, 1e-8);
        }
    }
}
