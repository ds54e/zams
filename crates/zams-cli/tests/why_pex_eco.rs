//! Exercise the public CLI and compare every ECO step to an independent solve.
#[path = "support/wave_b.rs"]
mod support;
use std::process::Command;
use support::{
    json::{self, Json},
    Case,
};

const DELAY: &str = "three routed nets
Vin in 0 pulse(0 1 1n 1p 1p 4n 8n) ac 1
Ra in a 100
Rb a b 100
Rc c 0 100
Cload b:1 0 2f
.tran 1p 2n
.meas tran td trig v(in) val=0.5 rise=1 targ v(b:1) val=0.5 rise=1
.end";

fn route(r: u32, cc: u32) -> String {
    format!(
        r#"*SPEF "IEEE 1481-1998"
*DESIGN "three"
*DIVIDER /
*DELIMITER :
*C_UNIT 1 FF
*R_UNIT 1 OHM
*NAME_MAP
*1 A
*2 B
*3 C
*PORTS
*2 O *C 12.25 -3.5
*3 I
*D_NET *1 10
*CAP
1 *1 10
*END
*D_NET *2 {}
*CONN
*P *2 O
*N *2:1 *C -2 31.25
*CAP
1 *2:1 60
2 *2:1 *3:1 {cc}
*RES
1 *2 *2:1 {r} W=1u L=10u layer=M5
*END
*D_NET *3 {}
*CONN
*P *3 I
*N *3:1
*CAP
1 *3:1 20
2 *3:1 *2:1 {cc}
*RES
1 *3 *3:1 50
*END
"#,
        60 + cc,
        20 + cc
    )
}

const ECO: &[&str] = &[
    "why",
    "pex",
    "d.sp",
    "--old-spef",
    "old.spef",
    "--new-spef",
    "new.spef",
];

fn deterministic(c: &Case, args: &[&str]) -> Json {
    let run = |threads: &str| {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&c.0)
            .env("RAYON_NUM_THREADS", threads)
            .args(args)
            .args(["--threads", threads])
            .output()
            .unwrap();
        assert!(output.status.success(), "{args:?} {output:?}");
        String::from_utf8(output.stdout).unwrap()
    };
    let one = run("1");
    assert_eq!(one, run("4"));
    json::parse(&one)
}

fn coords(j: &Json) -> Vec<f64> {
    j.array().iter().map(Json::number).collect()
}

fn check<'a>(report: &'a Json, kind: &str) -> &'a Json {
    report["checks"]
        .array()
        .iter()
        .find(|row| row["kind"].string() == kind)
        .unwrap()
}

#[test]
fn why_pex_eco_delay_matches_live_solves_and_physical_terminals() {
    let c = Case::new(DELAY);
    c.write("old.spef", &route(100, 5));
    c.write("bridge.spef", &route(2000, 5));
    c.write("new.spef", &route(2000, 25));
    let measure = |file| {
        let sim = c.run(&["sim", "d.sp", "--parasitics", file], 0);
        sim["runs"].array()[0]["measurements"]["td"].number()
    };
    let old = measure("old.spef");
    let bridge = measure("bridge.spef");
    let new = measure("new.spef");
    assert!(old < 50e-12 && new > 100e-12 && new > bridge && bridge > old);
    let result = deterministic(&c, &[ECO, &["--spec", "td < 50p", "--json"]].concat());
    let s = &result["summary"];
    assert_eq!(s["solves"].number(), 4.);
    assert_eq!(s["old_metric"].number(), old);
    assert_eq!(s["replay_all_metric"].number(), new);
    assert_eq!(s["new_metric"].number(), new);
    for field in ["delta_metric", "total_delta_metric", "sum_attributed_delta"] {
        assert_eq!(s[field].number(), new - old);
    }
    assert_eq!(s["residual"].number(), 0.);
    assert!(matches!(s["additive"], Json::True));
    let spec = check(&result, "spec");
    assert_eq!(spec["status"].string(), "FAIL");
    assert!(matches!(spec["binding"], Json::False));
    let nets = s["nets"].array();
    assert_eq!(
        nets.len(),
        1,
        "unchanged A and mirrored plate C must not be blamed"
    );
    let net = &nets[0];
    assert_eq!(net["net"].string(), "b");
    assert_eq!(net["status"].string(), "modified");
    assert_eq!(net["delta_r"].number(), 1900.);
    assert_eq!(net["delta_c"].number(), 0.);
    assert_eq!(net["delta_cc"].number(), 25. * 1e-15 - 5. * 1e-15);
    assert_eq!(net["delta_metric"].number(), new - old);

    let segments = s["segments"].array();
    assert_eq!(segments.len(), 2);
    let resistor = &segments[0];
    assert_eq!(resistor["rank"].number(), 1.);
    assert_eq!(resistor["net"].string(), "b");
    assert_eq!(resistor["kind"].string(), "R");
    assert_eq!(resistor["segment_id"].string(), "1");
    assert_eq!(resistor["metric_before"].number(), old);
    assert_eq!(resistor["metric_after"].number(), bridge);
    assert!(resistor["source_file"].string().ends_with("new.spef"));
    assert_eq!(resistor["delta_metric"].number(), bridge - old);
    assert_eq!(resistor["delta_r"].number(), 1900.);
    for site in [resistor, net] {
        assert_eq!(coords(&site["coord"]), [12.25, -3.5]);
        assert_eq!(coords(&site["bbox"]), [-2., -3.5, 12.25, 31.25]);
        assert_eq!(site["layer"].string(), "M5");
    }
    let coupling = &segments[1];
    assert_eq!(coupling["kind"].string(), "C_cc");
    assert_eq!(coupling["metric_before"].number(), bridge);
    assert_eq!(coupling["metric_after"].number(), new);
    assert_eq!(coupling["aggressor_net"].string(), "c");
    assert_eq!(coupling["delta_metric"].number(), new - bridge);
    assert_eq!(coupling["delta_cc"].number(), net["delta_cc"].number());
    let plate = &coupling["nodes"].array()[1];
    assert_eq!(plate["name"].string(), "c:1");
    assert!(matches!(plate["xy"], Json::Null));
    assert!(matches!(coupling["layer"], Json::Null));
}

#[test]
fn why_pex_eco_identical_files_are_exactly_zero() {
    let c = Case::new(DELAY);
    c.write("old.spef", &route(100, 5));
    let result = c.run(&[&ECO[..6], &["old.spef"]].concat(), 0);
    let s = &result["summary"];
    assert_eq!(s["solves"].number(), 2.);
    assert_eq!(
        s["old_metric"].number().to_bits(),
        s["new_metric"].number().to_bits()
    );
    for name in ["delta_metric", "sum_attributed_delta", "residual"] {
        assert_eq!(s[name].number().to_bits(), 0f64.to_bits());
    }
    assert!(s["nets"].array().is_empty());
    assert!(s["segments"].array().is_empty());
}

fn divider_extractions(c: &Case) {
    for (file, resistance) in [("old.spef", 1000), ("new.spef", 2000)] {
        c.write(
            file,
            &format!("*SPEF\n*R_UNIT 1 OHM\n*D_NET out 0\n*CONN\n*P out O\n*I Rload:1 I\n*RES\n1 out Rload:1 {resistance}\n*END"),
        );
    }
}

#[test]
fn issue_1935_why_pex_eco_uses_dc_rows_for_both_endpoints_and_replay() {
    let deck = "divider
Vin in 0 1
Rfeed in out 1k
Rload out 0 {rl}
.data tt rl
3k
.enddata
.dc data=tt
.data other rl
1k
2k
.enddata
.tran 1n 10n sweep data=other
.end";
    let c = Case::new(deck);
    divider_extractions(&c);
    for input in [deck.to_owned(), deck.replace("Vin", ".param rl=1k\nVin")] {
        c.write("d.sp", &input);
        let report = c.run(&[ECO, &["--spec", "v(out)>0.9"]].concat(), 0);
        let summary = &report["summary"];
        assert!((summary["old_metric"].number() - 4. / 5.).abs() < 1e-14);
        for field in ["new_metric", "replay_all_metric"] {
            assert!((summary[field].number() - 5. / 6.).abs() < 1e-14);
        }
    }
}

#[test]
fn issue_1935_why_pex_and_eco_discover_conditional_and_scoped_measurements() {
    let c = Case::new("");
    divider_extractions(&c);
    for (card, spec) in [
        (
            ".if (rl > 2k)\n.meas ac gain find vm(out) at=1k\n.endif",
            "gain>0.7",
        ),
        (
            ".subckt tap p\n.meas ac gain find vm(p) at=1k\n.ends\nX1 out tap",
            "x1.gain>0.7",
        ),
    ] {
        c.write(
            "d.sp",
            &format!(
                "divider
Vin in 0 DC 1 AC 1
Rfeed in out 1k
Rload out 0 {{rl}}
.data noisegrid freq
1k
.enddata
.noise v(out) Vin lin 1 {{freq}} {{freq}} sweep data=noisegrid
.data other rl
1k
2k
.enddata
.dc data=other
.data tt rl
3k
.enddata
.ac lin 1 1k 1k sweep data=tt
{card}
.end"
            ),
        );
        let report = c.run(
            &[
                "why",
                "pex",
                "d.sp",
                "--parasitics",
                "old.spef",
                "--spec",
                spec,
            ],
            0,
        );
        let s = &report["summary"];
        assert!((s["m_sch"].number() - 0.75).abs() < 1e-14);
        assert!((s["m_full"].number() - 0.8).abs() < 1e-14);
        for args in [ECO.to_vec(), [ECO, &["--spec", spec]].concat()] {
            let report = c.run(&args, 0);
            let s = &report["summary"];
            assert!((s["old_metric"].number() - 0.8).abs() < 1e-14);
            for field in ["new_metric", "replay_all_metric"] {
                assert!((s[field].number() - 5. / 6.).abs() < 1e-14);
            }
        }
    }
}

#[test]
fn why_pex_eco_keeps_a_pin_rebinding_out_of_the_last_resistor_delta() {
    let c = Case::new("divider\nVin in 0 1\nRfeed in out 1k\nRload out 0 1k\n.end");
    let old = "*SPEF
*R_UNIT 1 OHM
*D_NET out 0
*CONN
*P out O
*I Rload:1 I
*RES
1 out Rload:1 1000
*END";
    c.write("old.spef", old);
    let unbound = old.replace("*I ", "*P ");
    c.write("new.spef", &unbound.replace("1000", "2000"));
    // On the old host the wire is in series with Rload. As a port its far
    // end is unloaded, so the real new divider has just two 1 kohm arms.
    let j = c.run(&[ECO, &["--spec", "v(out) >= 0.6"]].concat(), 5);
    let s = &j["summary"];
    let (before, replay, after) = (2. / 3., 0.75, 0.5);
    assert_eq!(s["solves"].number(), 3.);
    assert!((s["old_metric"].number() - before).abs() < 1e-14);
    assert!((s["new_metric"].number() - after).abs() < 1e-14);
    assert!((s["delta_metric"].number() - (after - before)).abs() < 1e-14);
    assert!((s["sum_attributed_delta"].number() - (replay - before)).abs() < 1e-14);
    assert!((s["residual"].number() - (after - replay)).abs() < 1e-14);
    assert!(matches!(s["additive"], Json::False));
    for group in ["nets", "segments"] {
        let rows = s[group].array();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0]["delta_r"].number(), 1000.);
        assert_eq!(
            rows[0]["delta_metric"].number(),
            s["sum_attributed_delta"].number()
        );
    }
    let segment = &s["segments"].array()[0];
    assert!((segment["metric_after"].number() - replay).abs() < 1e-14);
    assert_eq!(
        segment["metric_after"].number(),
        s["replay_all_metric"].number()
    );
    let spec = check(&j, "spec");
    assert_eq!(spec["value"].number(), s["new_metric"].number());
    assert_eq!(spec["status"].string(), "FAIL");
    let additivity = check(&j, "additivity");
    assert_eq!(additivity["status"].string(), "INCONCLUSIVE");
    assert_eq!(additivity["value"].number(), s["residual"].number().abs());

    // With only the pin change, the entire measured delta is unmodeled.
    c.write("new.spef", &unbound);
    let j = c.run(&[ECO, &["--spec", "v(out)"]].concat(), 5);
    let s = &j["summary"];
    assert!(s["segments"].array().is_empty());
    assert_eq!(s["sum_attributed_delta"].number(), 0.);
    assert_eq!(s["residual"].number(), s["delta_metric"].number());

    // A real pin change stays inconclusive even at picovolt scale.
    c.write(
        "d.sp",
        "divider\nVin in 0 1p\nRfeed in out 1k\nRload out 0 1k\n.end",
    );
    let tiny = c.run(&[ECO, &["--spec", "v(out)"]].concat(), 5);
    assert!(matches!(tiny["summary"]["additive"], Json::False));
    assert!(check(&tiny, "additivity")["max"].number() < 1e-20);
}

#[test]
fn why_pex_eco_rejects_missing_conflicting_and_unreadable_inputs() {
    let c = Case::new(DELAY);
    let reject = |args: &[&str], code, want: &str| {
        let j = c.run(&[&ECO[..3], args].concat(), code);
        let message = j["diagnostics"].array()[0]["message"].string();
        assert!(message.contains(want), "{args:?} {message}");
    };
    for flag in ["--old-spef", "--new-spef"] {
        reject(&[flag, "missing.spef"], 2, "--old-spef and --new-spef");
    }
    for flag in ["--parasitics", "--spef", "--dspf"] {
        reject(&[&ECO[3..], &[flag, "single.spef"]].concat(), 2, flag);
    }
    reject(&ECO[3..], 3, "old.spef");
    c.write("old.spef", &route(100, 5));
    reject(&ECO[3..], 3, "new.spef");
    c.write("new.spef", "*SPEF\n*D_NET b 0\n*RES\n1 b b:1 999");
    reject(&ECO[3..], 3, "new.spef");
}

fn write_cap_eco(c: &Case) {
    for (name, cap) in [("old.spef", 1), ("new.spef", 2)] {
        c.write(
            name,
            &format!("*SPEF\n*C_UNIT 1 PF\n*D_NET out {cap}\n*CAP\n1 out {cap}\n*END"),
        );
    }
}

fn reject_measurement(cards: &str, args: &[&str], code: i32, want: &str) {
    let c = Case::new(&format!(
        "divider\nV1 in 0 1\nV2 low 0 0\nR1 in out 1k\nR2 out low 1k\n{cards}\n.end"
    ));
    write_cap_eco(&c);
    let j = c.run(&[ECO, args].concat(), code);
    assert_eq!(j["status"].string(), "ERROR");
    assert!(j["checks"].array().is_empty());
    let diagnostic = &j["diagnostics"].array()[0];
    assert_eq!(
        diagnostic["code"].string(),
        if code == 2 { "USAGE" } else { "INPUT" }
    );
    let message = diagnostic["message"].string();
    assert!(message.contains(want), "{message}");
}

#[test]
fn why_pex_eco_rejects_unknown_spec() {
    reject_measurement(
        ".dc V1 0 1 0.5\n.meas dc sample find v(out) at=1",
        &["--spec", "missing"],
        2,
        "unknown --spec metric \"missing\"",
    );
}

#[test]
fn why_pex_eco_requires_spec_for_multiple_measurements() {
    reject_measurement(
        ".dc V1 0 1 0.5\n.meas dc first min v(out)\n.meas dc second max v(out)",
        &[],
        2,
        "select one ECO measurement or voltage with --spec",
    );
}

#[test]
fn why_pex_eco_rejects_unsupported_measurement_analysis() {
    reject_measurement(
        ".meas noise sample find v(out) at=1",
        &[],
        3,
        "expected .meas tran|dc|ac",
    );
}

#[test]
fn why_pex_eco_rejects_two_axis_dc() {
    reject_measurement(
        ".dc V1 0 1 0.5 V2 0 1 0.5\n.meas dc sample find v(out) at=1",
        &[],
        3,
        "ECO DC measurements require a single sweep axis",
    );
}

#[test]
fn why_pex_eco_rejects_stepped_decks() {
    reject_measurement(
        ".param corner=1\n.step param corner list 1 2\n.dc V1 0 1 0.5\n.meas dc sample find v(out) at=1",
        &[],
        3,
        "why pex requires a single deck point",
    );
}

#[test]
fn why_pex_eco_added_removed_and_tied_segments_keep_their_own_sites() {
    let c = Case::new("divider\nVin in 0 1\nRa in a 1k\nRb in b 1k\nRc in c 1k\n.end");
    let header = "*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n";
    c.write(
        "old.spef",
        &format!(
            "{header}*D_NET a 0
*CONN
*P a O *C 1.5 -4
*RES
7 a 0 1000 layer=M2
*END
*D_NET b 4
*CAP
2 b 4
*END"
        ),
    );
    c.write(
        "new.spef",
        &format!(
            "{header}*D_NET c 5
*CAP
4 c 5
*END
*D_NET b 11
*CAP
1 b 4
2 b 7
*END"
        ),
    );
    let report = c.run(&[ECO, &["--spec", "v(a) > 0.7"]].concat(), 0);
    let s = &report["summary"];
    assert_eq!(s["old_metric"].number(), 0.5);
    assert_eq!(s["new_metric"].number(), 1.);
    assert_eq!(s["sum_attributed_delta"].number(), 0.5);
    let nets = s["nets"].array();
    assert_eq!(nets.len(), 3);
    for (row, (name, status)) in
        nets.iter()
            .zip([("a", "removed"), ("b", "modified"), ("c", "added")])
    {
        assert_eq!(row["net"].string(), name);
        assert_eq!(row["status"].string(), status);
    }
    let rows = s["segments"].array();
    assert_eq!(rows.len(), 4);
    let removed = &rows[0];
    assert_eq!(removed["status"].string(), "removed");
    assert_eq!(removed["delta_metric"].number(), 0.5);
    assert_eq!(removed["delta_r"].number(), -1000.);
    assert_eq!(coords(&removed["coord"]), [1.5, -4.]);
    assert_eq!(removed["layer"].string(), "M2");
    assert!(removed["source_file"].string().ends_with("old.spef"));
    assert!(matches!(removed["new_value"], Json::Null));
    for (row, (net, id, status)) in rows[1..].iter().zip([
        ("b", "1", "added"),
        ("b", "2", "modified"),
        ("c", "4", "added"),
    ]) {
        assert_eq!(row["net"].string(), net);
        assert_eq!(row["segment_id"].string(), id);
        assert_eq!(row["status"].string(), status);
        assert_eq!(row["delta_metric"].number(), 0.);
        for key in ["coord", "bbox", "layer"] {
            assert!(matches!(row[key], Json::Null));
        }
    }
    assert_eq!(rows[1]["delta_c"].number(), 4. * 1e-15);
    assert_eq!(rows[2]["delta_c"].number(), 7. * 1e-15 - 4. * 1e-15);
    assert_eq!(nets[1]["delta_c"].number(), 7. * 1e-15);
}

#[test]
fn why_pex_eco_ac_gain_matches_the_one_pole_response() {
    let c = Case::new("low-pass\nV1 in 0 0 ac 1\nR1 in out 1k\n.ac lin 2 100meg 200meg\n.meas ac gain find vm(out) at=100meg\n.end");
    write_cap_eco(&c);
    let j = c.run(&[ECO, &["--spec", "gain > 0.75"]].concat(), 0);
    let s = &j["summary"];
    let gain = |pf| 1. / f64::hypot(1., std::f64::consts::TAU * 0.1 * pf);
    assert!((s["old_metric"].number() - gain(1.)).abs() < 1e-14);
    assert!((s["new_metric"].number() - gain(2.)).abs() < 1e-14);
    assert!((s["delta_metric"].number() - (gain(2.) - gain(1.))).abs() < 1e-14);
    assert_eq!(s["segments"].array()[0]["delta_c"].number(), 1e-12);
    assert!((check(&j, "additivity")["max"].number() - 1e-10).abs() < 1e-24);
}

#[test]
fn why_pex_eco_replays_biased_diode_ac_and_transient_against_live_solves() {
    let c = Case::new(
        "forward-biased diode
V1 in 0 dc 0.8 ac 1 pulse(0.8 1 1n 10p 10p 3n 8n)
D1 out 0 clamp
.model clamp D(is=1e-14 n=1)
.ac lin 2 100meg 200meg
.meas ac gain find vm(out) at=100meg
.tran 1p 2n
.meas tran sample find v(out) at=1.1n
.end",
    );
    for (name, r, cap) in [("old", 1000, 1), ("bridge", 2000, 1), ("new", 2000, 4)] {
        c.write(
            &format!("{name}.spef"),
            &format!(
                "*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 PF\n*D_NET out {cap}\n*CAP\n2 out {cap}\n*RES\n1 in out {r}\n*END"
            ),
        );
    }
    for (analysis, spec) in [("ac", "gain"), ("sim", "sample")] {
        let values = ["old.spef", "bridge.spef", "new.spef"].map(|file| {
            let j = c.run(
                &[analysis, "d.sp", "--parasitics", file, "--probe", "v(out)"],
                0,
            );
            j["runs"].array()[0]["measurements"][spec].number()
        });
        assert!(values[0] > values[1] && values[1] > values[2]);
        let j = c.run(&[ECO, &["--spec", spec]].concat(), 0);
        let s = &j["summary"];
        assert_eq!(s["old_metric"].number(), values[0]);
        assert_eq!(s["new_metric"].number(), values[2]);
        assert!(matches!(s["additive"], Json::True));
        let segments = s["segments"].array();
        assert_eq!(segments.len(), 2);
        for segment in segments {
            let step = segment["step"].number() as usize;
            assert_eq!(segment["metric_before"].number(), values[step - 1]);
            assert_eq!(segment["metric_after"].number(), values[step]);
        }
    }
}

#[test]
fn why_pex_eco_builds_and_removes_a_leaf_first_numbered_route() {
    let c = Case::new(
        "route
V1 in 0 1 ac 1
R1 in out 1k
R2 out 0 1k
.ac lin 2 100meg 200meg
.meas ac gain find vm(out) at=100meg
.end",
    );
    c.write(
        "old.spef",
        "*SPEF
*R_UNIT 1 OHM
*C_UNIT 1 FF
*D_NET out 10
*CAP
1 out 10
*END",
    );
    c.write(
        "new.spef",
        "*SPEF
*R_UNIT 1 OHM
*C_UNIT 1 FF
*D_NET out 910
*CAP
1 out 10
2 out:3 900
*RES
1 out:2 out:3 10
2 out:1 out:2 100
3 out out:1 100
*END",
    );
    let forward = c.run(ECO, 0);
    let backward = c.run(
        &[
            "why",
            "pex",
            "d.sp",
            "--new-spef",
            "old.spef",
            "--old-spef",
            "new.spef",
        ],
        0,
    );
    let delta = forward["summary"]["delta_metric"].number();
    assert!(delta < -0.03);
    assert_eq!(backward["summary"]["delta_metric"].number(), -delta);
    for (j, sign) in [(&forward, 1.), (&backward, -1.)] {
        let s = &j["summary"];
        assert_eq!(s["segments"].array().len(), 4);
        assert!(matches!(s["additive"], Json::True));
        let out = &s["nets"].array()[0];
        assert_eq!(out["delta_r"].number(), sign * 210.);
        assert_eq!(out["delta_c"].number(), sign * 900. * 1e-15);
    }
}

#[test]
fn why_pex_eco_short_to_finite_wire_keeps_the_physical_pair() {
    let c = Case::new("divider\nVin in 0 1\nRload out 0 1k\n.end");
    for (name, r, cap) in [("old", 0, 10), ("new", 1000, 20)] {
        c.write(
            &format!("{name}.spef"),
            &format!(
                "*SPEF
*R_UNIT 1 OHM
*C_UNIT 1 FF
*D_NET out {cap}
*CONN
*P in I *C 0 0
*P out O *C 6 8
*CAP
2 out {cap}
*RES
1 in out {r} layer=M3
*END"
            ),
        );
    }
    let report = c.run(&[ECO, &["--spec", "v(out)"]].concat(), 0);
    let s = &report["summary"];
    assert_eq!(s["old_metric"].number(), 1.);
    assert_eq!(s["new_metric"].number(), 0.5);
    let r = &s["segments"].array()[0];
    assert_eq!(r["delta_metric"].number(), -0.5);
    assert_eq!(r["delta_r"].number(), 1000.);
    assert_eq!(coords(&r["coord"]), [0., 0.]);
    assert_eq!(coords(&r["bbox"]), [0., 0., 6., 8.]);
}

#[test]
fn why_pex_eco_ranks_interacting_pin_resistances_after_unit_conversion() {
    let c = Case::new(
        "ladder
Vin in 0 0
Rfeed in a 1k
Rmid a b 1k
Rload b 0 1k
.dc Vin 0 1 0.5
.meas dc sample find v(Rload:1) at=1
.meas dc doubled param='2*sample'
.end",
    );
    let old = "*SPEF
*R_UNIT 1 OHM
*C_UNIT 1 FF
*D_NET a 0
*CONN
*P a I
*I Rmid:1 B
*RES
1 a Rmid:1 100
*END
*D_NET b 0
*CONN
*P b O
*I Rload:1 B
*RES
1 b Rload:1 900
*END";
    c.write("old.spef", old);
    let new = old
        .replace("1 OHM", "1 KOHM")
        .replace("a Rmid:1 100", "Rmid:1 a 0.2")
        .replace("b Rload:1 900", "Rload:1 b 2.9");
    c.write("new.spef", &new);
    let j = c.run(&[ECO, &["--spec", "doubled > 0.45"]].concat(), 0);
    let s = &j["summary"];
    // The series path is 4.0, 4.1 and 6.1 kohm in replay order.
    let [start, mid, end] = [4., 4.1, 6.1].map(|r| 2. / r);
    assert!((s["old_metric"].number() - start).abs() < 1e-14);
    assert!((s["new_metric"].number() - end).abs() < 1e-14);
    for group in ["nets", "segments"] {
        let rows = s[group].array();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0]["net"].string(), "b");
        assert_eq!(rows[0]["delta_r"].number(), 2000.);
        assert!((rows[0]["delta_metric"].number() - (end - mid)).abs() < 1e-14);
        assert_eq!(rows[1]["net"].string(), "a");
        assert!((rows[1]["delta_metric"].number() - (mid - start)).abs() < 1e-14);
    }
    assert!(matches!(s["additive"], Json::True));
}

#[test]
fn spectre_pex_uses_the_file_source_bias_before_and_after_extraction() {
    let c = Case::new(
        "simulator lang=spectre
Vpad (vdd 0) vsource dc=1
Iload (load 0) isource dc=3m type=pwl file=\"load.txt\"
Rleak (load 0) resistor r=1k
op1 dc",
    );
    c.write("load.txt", "0 1m\n1n 5m\n");
    c.write("wire.dspf", "R1 vdd load 10 W=1u layer=M1\n");
    let run = |n| {
        let report = c.run(
            &[
                "why",
                "pex",
                "d.sp",
                "--parasitics",
                "wire.dspf",
                "--spec",
                "v(load) > 0.97",
                "--threads",
                n,
            ],
            0,
        );
        let summary = &report["summary"];
        assert_eq!(summary["verdict"].string(), "EXPLAINED");
        ["m_sch", "m_full", "m_joint"].map(|k| summary[k].number())
    };
    let values = run("1");
    assert_eq!(values.map(f64::to_bits), run("4").map(f64::to_bits));
    assert_eq!(values[0], -3.);
    assert!((values[1] - 97. / 101.).abs() < 1e-12);
    assert_eq!(values[2], values[0]);
}

#[test]
fn spectre_eco_uses_dc_for_every_edit_and_waveform_for_tran() {
    let c = Case::new("source");
    c.write("load.scs", "simulator lang=spectre
Vpad (vdd 0) vsource dc=1
Iload (load 0) isource dc=3m type=pulse val0=1m val1=5m delay=1n rise=0.2n fall=0.2n width=1n period=4n
t tran stop=2n step=10p
simulator lang=spice
.meas tran sample find v(load) at=0.5n");
    c.write("old.dspf", "R1 vdd load 10 W=1u layer=M1\n");
    c.write("new.dspf", "R1 vdd load 20 W=1u layer=M1\n");
    for (spec, before, after) in [("v(load)", 0.97, 0.94), ("sample", 0.99, 0.98)] {
        let run = |n| {
            let result = c.run(
                &[
                    "why",
                    "pex",
                    "load.scs",
                    "--old-spef",
                    "old.dspf",
                    "--new-spef",
                    "new.dspf",
                    "--spec",
                    spec,
                    "--threads",
                    n,
                ],
                0,
            );
            ["old_metric", "new_metric", "replay_all_metric"].map(|k| result["summary"][k].number())
        };
        let values = run("1");
        assert_eq!(values.map(f64::to_bits), run("4").map(f64::to_bits));
        for (v, expected) in values.into_iter().zip([before, after, after]) {
            assert!((v - expected).abs() < 1e-12, "{spec}: {v}");
        }
    }
}

#[test]
fn why_pex_eco_uses_current_bias_for_every_step_and_waveform_for_tran() {
    let c = Case::new(
        "ECO divider
I1 0 out dc 1m pulse(0 1m 1n 1n 1n 4n 8n)
Rload out 0 1k
.tran 1p 4n
.meas tran sample find v(out) at=0.5n
.end",
    );
    for (file, ohms) in [("old.spef", 1000), ("new.spef", 3000)] {
        c.write(
            file,
            &format!(
                "*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 PF\n*D_NET out 0\n*RES\n1 out 0 {ohms}\n*END"
            ),
        );
    }
    for (spec, before, after) in [("v(out)", 0.5, 0.75), ("sample", 0., 0.)] {
        let result = c.run(&[ECO, &["--spec", spec]].concat(), 0);
        let s = &result["summary"];
        assert_eq!(s["old_metric"].number(), before);
        assert_eq!(s["new_metric"].number(), after);
        assert_eq!(s["replay_all_metric"].number(), after);
    }
}

#[test]
fn why_pex_differential_voltage_keeps_both_terminals_in_every_solve() {
    let c = Case::new(
        "bridge
V1 in 0 1
R1 in a 1k
R2 a 0 1k
R3 in b 1k
R4 b 0 1k
.op
.end",
    );
    c.write(
        "w.dspf",
        "*|DSPF 1.3
*|NET a 1f
*|I (R1:2 R1 2 B)
*|I (R2:1 R2 1 B)
Rw1 R1:2 a 100
Rw2 a R2:1 10
C1 a 0 1f",
    );
    // Compare the raw attribution, since --json also reports the thread budget.
    let args = ["why", "pex", "d.sp", "--parasitics", "w.dspf", "--spec"];
    let solve = |spec| deterministic(&c, &[&args[..], &[spec]].concat());
    let expected = 1010. / 2110. - 0.5;
    let s = solve("v(a,b) > -0.01");
    assert_eq!(s["verdict"].string(), "EXPLAINED");
    assert_eq!(s["screen"].string(), "adjoint");
    assert_eq!(s["m_sch"].number(), 0.);
    assert_eq!(s["m_joint"].number(), 0.);
    assert!((s["m_full"].number() - expected).abs() < 1e-14);
    let net = &s["nets"].array()[0];
    assert_eq!(net["nets"].array()[0].string(), "a");
    for key in ["loo", "aoi"] {
        assert!((net[key].number() - expected).abs() < 1e-14);
    }
    let pass = solve("v(a,b) < 1");
    assert_eq!(pass["verdict"].string(), "NO_VIOLATION");
    assert_eq!(pass["m_sch"].number(), 0.);
    assert_eq!(pass["m_full"].number(), s["m_full"].number());
    assert!(pass["nets"].array().is_empty());
}

#[test]
fn why_pex_keeps_measurement_terminals_and_current_with_an_explicit_probe() {
    let c = Case::new(
        "bridge
.param load=1k
V1 in 0 1 ac 1
R1 in a 1k
R2 a 0 {load}
R3 in b 1k
R4 b 0 1k
.dc V1 0 1 1
.meas dc supply find i(V1) at=1
.meas dc diff find v(a,b) at=1
.ac lin 2 1k 2k
.meas ac gain find vm(a,b) at=1k
.tran 1p 5p
.meas tran sample find v(a,b) at=3p
.end",
    );
    c.write("w.dspf", "*|NET a 0\nRw a 0 1k");
    // The override gives V(a) = 2/3 V before extraction and 2/5 V after.
    // V(b) stays at 1/2 V. Only the spec determines the selected column.
    for (spec, sch, full) in [
        ("v(a,b) > 0", 1. / 6., -0.1),
        ("diff > 0", 1. / 6., -0.1),
        ("sample > 0", 1. / 6., -0.1),
        ("gain > 0.15", 1. / 6., 0.1),
        ("supply > -1m", -1. / 1200., -1.1e-3),
    ] {
        let s = deterministic(
            &c,
            &[
                "why",
                "pex",
                "d.sp",
                "--parasitics",
                "w.dspf",
                "--probe",
                "i(V1),v(a,b)",
                "--set",
                "load=2k",
                "--spec",
                spec,
            ],
        );
        assert_eq!(s["verdict"].string(), "EXPLAINED", "{spec}");
        assert!((s["m_sch"].number() - sch).abs() < 1e-14, "{spec}");
        assert!((s["m_full"].number() - full).abs() < 1e-14, "{spec}");
        assert_eq!(s["m_joint"].number(), s["m_sch"].number());
    }
}

#[test]
fn why_pex_operating_point_measurement_ranks_by_rc_without_an_adjoint() {
    let c = Case::new(
        "divider
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.op
.meas dc vo find v(out) at=0
.end",
    );
    // The other net has more capacitance but a much smaller RC product.
    c.write(
        "w.dspf",
        "*|NET a 0\nRa a 0 1\nCa a 0 10f\n*|NET out 0\nRw out 0 1k\nCw out 0 1f",
    );
    let args = [
        "why",
        "pex",
        "d.sp",
        "--parasitics",
        "w.dspf",
        "--top-nets",
        "1",
        "--spec",
    ];
    let s = deterministic(&c, &[&args[..], &["vo > 0.4"]].concat());
    assert_eq!(s["screen"].string(), "rc_magnitude");
    assert_eq!(s["adjoint_passes"].number(), 0.);
    assert_eq!(s["verdict"].string(), "EXPLAINED");
    assert_eq!(s["nets"].array()[0]["nets"].array()[0].string(), "out");
    assert!((s["m_full"].number() - 1. / 3.).abs() < 1e-14);

    let j = c.run(&[&args[..], &["i(V1) > 0"]].concat(), 3);
    assert!(j["diagnostics"].array()[0]["message"]
        .string()
        .contains("unknown --spec metric i(v1)"));
}

#[test]
fn why_pex_eco_allows_roundoff_between_independent_nonlinear_solves() {
    let c = Case::new(
        "two level-1 stages
V1 in 0 1.2
R1 in out 1k
M1 out in 0 0 nm w=2u l=1u
M2 z out 0 0 nm w=4u l=1u
R2 in z 2k
.model nm nmos level=1 vto=0.4 kp=200u lambda=0.05
.op
.end",
    );
    let header = "*SPEF
*DIVIDER /
*DELIMITER :
*C_UNIT 1 FF
*R_UNIT 1 OHM
*D_NET out 0
*CONN
*I R1:2 O
*I M1:d O
*I M2:g I
*RES";
    c.write(
        "old.spef",
        &format!("{header}\n1 out R1:2 35\n2 out M1:d 120\n3 out M2:g 20\n*END"),
    );
    c.write(
        "new.spef",
        &format!("{header}\n1 out:1 R1:2 35\n2 out:1 out 50\n3 out M1:d 20\n4 out M2:g 20\n*END"),
    );
    let j = deterministic(&c, &[ECO, &["--spec", "v(z)", "--json"]].concat());
    let s = &j["summary"];
    let old = s["old_metric"].number();
    let new = s["new_metric"].number();
    assert!((old - 0.8362863545703689).abs() < 1e-12);
    assert!((new - 0.8435897298220998).abs() < 1e-12);
    let residual = s["residual"].number();
    assert_eq!(residual, new - s["replay_all_metric"].number());
    assert!(residual.abs() < 1e-12);
    assert!(matches!(s["additive"], Json::True));
    let check = check(&j, "additivity");
    assert_eq!(check["status"].string(), "PASS");
    assert_eq!(check["value"].number(), residual.abs());
    assert!(check["max"].number() < (new - old) * 1e-6);
}

#[test]
fn why_pex_eco_near_balanced_nonlinear_pair_uses_terminal_voltages() {
    // Both arms are rerouted. The difference is tiny at either endpoint,
    // even though the partially edited bridge is far from balanced.
    for (r2, expected) in [(1000., -1e-12..1e-12), (1000.03, 9.8e-6..9.9e-6)] {
        let c = matched_stages(r2);
        let j = deterministic(&c, &[ECO, &["--spec", "v(p,n)", "--json"]].concat());
        let s = &j["summary"];
        for field in ["old_metric", "new_metric", "replay_all_metric"] {
            assert!(expected.contains(&s[field].number()));
        }
        assert!(s["segments"]
            .array()
            .iter()
            .any(|step| step["metric_after"].number().abs() > 0.02));
        let tolerance = check(&j, "additivity")["max"].number();
        assert!((tolerance - 1.2e-10).abs() < 1e-24);
        assert_eq!(
            s["residual"].number(),
            s["new_metric"].number() - s["replay_all_metric"].number()
        );
        assert!(s["residual"].number().abs() <= tolerance);
        assert!(matches!(s["additive"], Json::True));

        let j = deterministic(&c, &[ECO, &["--spec", "vos", "--json"]].concat());
        assert!(matches!(j["summary"]["additive"], Json::True));
        assert!((check(&j, "additivity")["max"].number() - 1.2e-10).abs() < 1e-24);
    }
}

#[test]
fn why_pex_eco_scales_only_the_selected_voltage_at_its_sample() {
    let c = Case::new(
        "divider
V1 in 0 pulse(0.25 1 1n 1p 1p 2n 4n)
R1 in out 1k
R2 out 0 1k
.dc V1 0 1 0.5
.meas dc vo find v(out) at=0.25
.meas dc threshold find v(out) when v(in)=0.25
.meas dc lowest min v(out) from=0.25
.meas dc mean avg v(out) to=0.25
.meas dc supply find i(V1) at=0.25
.tran 1p 2n
.meas tran sample find v(out) at=0.5n
.end",
    );
    write_cap_eco(&c);
    // Both analyses reach 1 V elsewhere. The requested points see only 0.25 V.
    for (spec, scale) in [
        ("vo", 0.25),
        ("threshold", 0.25),
        ("lowest", 0.25),
        ("mean", 0.25),
        ("sample", 0.25),
        ("supply", 0.25 / 2000.),
    ] {
        let j = deterministic(&c, &[ECO, &["--spec", spec, "--json"]].concat());
        let tolerance = check(&j, "additivity")["max"].number();
        assert!((tolerance / (scale * 1e-10) - 1.).abs() < 1e-14, "{spec}");
    }
}

#[test]
fn why_pex_eco_split_supply_uses_node_voltages_even_at_zero_output() {
    // Place the balanced observation row before the two stiff rails.
    let c = Case::new(
        "balanced divider
V1 zhi 0 1.2
V2 zlo 0 -1.2
R1 zhi out 1k
R2 out zlo 1k
R3 zhi zlo 0.1
.op
.meas dc vo find v(out) at=0
.end",
    );
    // Add equal paths to both rails, in a different stamp order from replay.
    // The supply current exceeds 24 A and must not enter the voltage scale.
    let header = "*SPEF\n*R_UNIT 1 OHM\n*D_NET out 0\n*RES";
    c.write(
        "old.spef",
        &format!("{header}\n1 out zhi 120\n2 out zlo 120\n*END"),
    );
    c.write(
        "new.spef",
        &format!("{header}\n2 out zlo 120\n3 out zhi 35\n1 out zhi 120\n4 out zlo 35\n*END"),
    );
    for spec in ["v(out)", "vo"] {
        let j = deterministic(&c, &[ECO, &["--spec", spec, "--json"]].concat());
        let s = &j["summary"];
        for field in ["old_metric", "new_metric", "replay_all_metric"] {
            assert!(s[field].number().abs() < 1e-14);
        }
        assert!((check(&j, "additivity")["max"].number() - 1.2e-10).abs() < 1e-24);
        assert!(matches!(s["additive"], Json::True));
    }
}

#[test]
fn why_pex_eco_matched_skew_uses_crossing_times() {
    let c = matched_stages(1000.);
    let j = deterministic(&c, &[ECO, &["--spec", "skew", "--json"]].concat());
    let s = &j["summary"];
    for field in ["old_metric", "new_metric", "replay_all_metric"] {
        assert!(s[field].number().abs() < 1e-20);
    }
    let crossing = c.run(&[ECO, &["--spec", "crossing"]].concat(), 0);
    let scale = check(&crossing, "additivity")["max"].number();
    assert!((check(&j, "additivity")["max"].number() / scale - 1.).abs() < 1e-10);
    assert!(matches!(s["additive"], Json::True));
}

#[test]
fn why_pex_eco_nonlinear_transient_measurement_keeps_its_own_scale() {
    let c = matched_stages(1000.03);
    let crossing = |file| {
        let j = c.run(&["sim", "d.sp", "--parasitics", file], 0);
        j["runs"].array()[0]["measurements"]["crossing"].number()
    };
    let j = deterministic(&c, &[ECO, &["--spec", "crossing", "--json"]].concat());
    let s = &j["summary"];
    let old = crossing("old.spef");
    let new = crossing("new.spef");
    assert!(old - new > 100e-12);
    assert_eq!(s["old_metric"].number(), old);
    assert_eq!(s["new_metric"].number(), new);
    let scale = old
        .abs()
        .max(new.abs())
        .max(s["replay_all_metric"].number().abs());
    assert_eq!(check(&j, "additivity")["max"].number(), 1e-10 * scale);
    assert!(matches!(s["additive"], Json::True));
}

fn matched_stages(r2: f64) -> Case {
    let c = Case::new(&format!(
        "matched stages
V1 in 0 dc 1.2 pulse(0.9 1.2 0.1n 0.1n 0.1n 2n 4n)
R1 in p 1k
R2 in n {r2}
M1 p in 0 0 nm w=10u l=1u
M2 n in 0 0 nm w=10u l=1u
C1 p 0 500f
C2 n 0 500f
Rdiff p n 10k
.model nm nmos level=1 vto=0.4 kp=200u lambda=0.05
.tran 1p 1n
.measure tran crossing when v(p)=0.62 fall=1
.measure tran vos find v(p,n) at=0.9n
.measure tran skew trig v(p) val=0.62 fall=1 targ v(n) val=0.62 fall=1
.end"
    ));
    for (file, split) in [("old.spef", false), ("new.spef", true)] {
        let mut spef = String::from("*SPEF\n*R_UNIT 1 OHM\n");
        for (x, i) in [("p", 1), ("n", 2)] {
            spef.push_str(&format!(
                "*D_NET {x} 0\n*CONN\n*I R{i}:2 O\n*I M{i}:d O\n*RES\n"
            ));
            let wires = if split {
                format!("1 {x}:1 {x} 50\n2 {x} M{i}:d 20\n3 {x}:1 R{i}:2 35")
            } else {
                format!("1 {x} R{i}:2 35\n2 {x} M{i}:d 120")
            };
            spef.push_str(&format!("{wires}\n*END\n"));
        }
        c.write(file, &spef);
    }
    c
}

#[test]
fn why_pex_eco_replays_reduced_dspf_port_ties_once() {
    let c = Case::new("strap\nV1 in 0 1\nR1 in a 1k\nR2 b 0 1k\nR3 c 0 1k\n.op\n.end");
    for (name, ohms) in [("old", 100), ("new", 200)] {
        let spef = format!("{name}.spef");
        let dspf = format!("{name}.dspf");
        c.write(
            &spef,
            &format!(
                "*SPEF
*DIVIDER /
*DELIMITER :
*C_UNIT 1 PF
*R_UNIT 1 OHM
*PORTS
a B
b B
c B
*D_NET a 0
*CONN
*P a B
*P b B
*P c B
*RES
1 a b 0
2 b c {ohms}
*END"
            ),
        );
        c.run(
            &[
                "pdk",
                "rc",
                "--netlist",
                &spef,
                "--reduce",
                &dspf,
                "--rtol",
                "0",
            ],
            0,
        );
        let reduced = std::fs::read_to_string(c.0.join(dspf)).unwrap();
        assert!(reduced.contains("R__zams_short_0 b a 0"));
    }
    // With a and b strapped, V(c) = 1 / (3 + 2 Rwire / 1 kOhm).
    let (old, new) = (1. / 3.2, 1. / 3.4);
    let compare = |a: &str, b: &str| {
        let args = ["why", "pex", "d.sp", "--old-spef", a, "--new-spef", b];
        deterministic(&c, &[&args[..], &["--spec", "v(c)"]].concat())
    };
    for ext in ["spef", "dspf"] {
        let s = compare(&format!("old.{ext}"), &format!("new.{ext}"));
        assert!((s["old_metric"].number() - old).abs() < 1e-14);
        assert!((s["new_metric"].number() - new).abs() < 1e-14);
        assert_eq!(s["replay_all_metric"].number(), s["new_metric"].number());
        assert_eq!(s["residual"].number(), 0.);
        assert!(matches!(s["additive"], Json::True));
        for group in ["nets", "segments"] {
            let rows = s[group].array();
            assert_eq!(rows.len(), 1);
            assert_eq!(rows[0]["net"].string(), "a");
            assert_eq!(rows[0]["delta_r"].number(), 100.);
            assert!((rows[0]["delta_metric"].number() - (new - old)).abs() < 1e-14);
        }
    }

    // Editing the tie itself must also work in either direction.
    c.write("open.dspf", "*|DSPF 1.3\nR__zams_parasitic_0 a c 200");
    let open = 1. / 2.2;
    for (a, b, delta) in [
        ("open.dspf", "new.dspf", new - open),
        ("new.dspf", "open.dspf", open - new),
    ] {
        let s = compare(a, b);
        assert!(matches!(s["additive"], Json::True));
        assert_eq!(s["replay_all_metric"].number(), s["new_metric"].number());
        let rows = s["segments"].array();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0]["segment_id"].string(), "R__zams_short_0");
        assert!((rows[0]["delta_metric"].number() - delta).abs() < 1e-14);
    }
}

#[test]
fn why_pex_eco_parallel_spef_jumpers_share_one_constraint() {
    let c = Case::new("strap\nV1 in 0 1\nR1 in a 1k\nR2 b 0 1k\n.end");
    for (file, ohms) in [("old.spef", 1000), ("new.spef", 2000)] {
        c.write(
            file,
            &format!(
                "*SPEF
*R_UNIT 1 OHM
*D_NET a 0
*CONN
*P a B
*P b B
*RES
1 a b 0
2 b a 0
3 b 0 {ohms}
*END"
            ),
        );
    }
    let s = deterministic(&c, &[ECO, &["--spec", "v(b)"]].concat());
    assert_eq!(s["segments"].array().len(), 1);
    assert_eq!(s["segments"].array()[0]["segment_id"].string(), "3");
    assert!((s["old_metric"].number() - 1. / 3.).abs() < 1e-14);
    assert!((s["new_metric"].number() - 0.4).abs() < 1e-14);
    assert!(matches!(s["additive"], Json::True));
    assert_eq!(s["replay_all_metric"].number(), s["new_metric"].number());
}

#[test]
fn why_pex_eco_three_port_strap_can_change_representative_mid_replay() {
    let c = Case::new("strap\nV1 in 0 1\nR1 in a 1k\nR2 b 0 1k\nR3 c 0 1k\n.end");
    let common = "*|DSPF 1.3\n*|NET a 0\nR__zams_short_0 b a 0";
    let old = format!("{common}\nR__zams_short_1 c a 0");
    c.write("old.dspf", &old);
    c.write("new.dspf", &format!("{common}\nR__zams_short_1 c b 0"));
    // The new tie is added before the old one is removed, closing a triangle.
    // Also check a direct import of that intermediate circuit.
    c.write("triangle.dspf", &format!("{old}\nR__zams_short_2 c b 0"));
    for (file, edits) in [("new.dspf", 2), ("triangle.dspf", 1)] {
        let s = deterministic(
            &c,
            &[
                "why",
                "pex",
                "d.sp",
                "--old-spef",
                "old.dspf",
                "--new-spef",
                file,
                "--spec",
                "v(c)",
            ],
        );
        assert_eq!(s["segments"].array().len(), edits);
        assert!((s["old_metric"].number() - 1. / 3.).abs() < 1e-14);
        assert!((s["new_metric"].number() - 1. / 3.).abs() < 1e-14);
        assert!(matches!(s["additive"], Json::True));
        assert_eq!(s["replay_all_metric"].number(), s["new_metric"].number());
        for segment in s["segments"].array() {
            assert_eq!(segment["delta_metric"].number(), 0.);
        }
    }
}

#[test]
fn why_pex_eco_measures_device_current_on_each_extracted_network() {
    let c = Case::new(
        "divider
Vin in 0 1
Rfeed in out 1k
Rload out 0 3k
.tran 1n 10n
.meas tran ir min i(Rfeed)
.end",
    );
    divider_extractions(&c);
    let report = c.run(&[ECO, &["--spec", "ir"]].concat(), 0);
    let summary = &report["summary"];
    assert!((summary["old_metric"].number() - 1. / 5000.).abs() < 1e-15);
    assert!((summary["new_metric"].number() - 1. / 6000.).abs() < 1e-15);
}
