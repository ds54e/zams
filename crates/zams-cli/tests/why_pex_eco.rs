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

fn run(c: &Case, threads: &str) -> Vec<u8> {
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&c.0)
        .args(ECO)
        .args(["--spec", "td < 50p", "--threads", threads, "--json"])
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    output.stdout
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
    let bytes = run(&c, "1");
    assert_eq!(bytes, run(&c, "4"));
    let result = json::parse(std::str::from_utf8(&bytes).unwrap());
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
