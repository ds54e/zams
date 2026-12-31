#[path = "../support/wave_a.rs"]
mod wave_a;
use json::Json;
use wave_a::*;

const CLOCK: &str = "PWL(0 0 9.4p 0 10.4p 1)";
const SETUP: &str =
    r#""setup_hold":[{"name":"test","data":"data","clock":"clk","setup_ps":1,"hold_ps":1}]"#;
fn map(check: &str) -> String {
    format!(
        r#"{{"schema_version":3,"structure":{{"timing_max_step_ps":0.1,"settings":{{"high_ratio":0.6,"low_ratio":0.4}},"ports":{{"a2d":[{{"port":"data","node":"out"}},{{"port":"clk","node":"c"}}]}}}},"checks":{{{check}}}}}"#
    )
}
fn deck(b: &Bench, data: &str, clock: &str) {
    b.put("dut.sv", "module dut(input data,clk); endmodule\n");
    b.put(
        "d.sp",
        &format!("Timing\nVdd vdd 0 1\nVd out 0 {data}\nVc c 0 {clock}\n.tran 1p 50p\n.end\n"),
    );
}
fn check<'a>(r: &'a Json, name: &str) -> &'a Json {
    r["checks"]
        .array()
        .iter()
        .find(|c| c["name"].string() == name)
        .unwrap()
}
fn ps(c: &Json, expected: f64) {
    let actual = c.number() * 1e12;
    assert!((actual - expected).abs() < 0.01, "{actual} vs {expected}")
}
fn rc_deck(b: &Bench, step_ps: u32) {
    b.put("dut.sv", "module dut(input data,clk); endmodule\n");
    b.put(
        "d.sp",
        &format!(
            "Timing
Vdd vdd 0 1
Vd d 0 PWL(0 0 8p 0 9p 1)
R1 d out 1000
C1 out 0 20f
Vc c 0 PWL(0 0 39.7p 0 40.7p 1)
.tran {step_ps}p 50p
.end
"
        ),
    );
}

#[test]
fn closed_form_rc_two_steps_and_uncertainty() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    rc_deck(&b, 1);
    let r = b.cosim(&map(SETUP), "icarus", &["--verify-timing"], 0);
    let c = check(&r, "test_physical_setup");
    let exact = 8. + 20. * (20. * 0.05_f64.exp_m1() / 0.4).ln();
    ps(&c["value"], 40.3 - exact);
    assert!(c["uncertainty_s"].number() < 1e-14);
    let near = map(SETUP).replace(
        "\"setup_ps\":1",
        &format!("\"setup_ps\":{}", c["value"].number() * 1e12),
    );
    let r = b.cosim(&near, "icarus", &["--verify-timing"], 5);
    assert_eq!(
        check(&r, "test_physical_setup")["status"].string(),
        "INCONCLUSIVE"
    );
}

#[test]
fn issue_1854_verified_timing_covers_rc_crossing_error() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module dut(input wire ck, d, output reg q);
  initial q = 0;
  always @(posedge ck) q <= d;
endmodule\n",
    );
    // The fast deck takes its largest steps between edges. The slow deck
    // reaches the step cap near the crossing too.
    for (scale, cap, setup) in [(1, 1000, 49.8), (10, 200, 494.24)] {
        let k = f64::from(scale);
        let ns = |ps: u32| f64::from(ps * scale) / 1000.;
        let period = ns(10000);
        let edge = ns(20);
        b.put(
            "d.sp",
            &format!(
                "Data through RC into a flop
Vdd vdd 0 1.2
Vck ck 0 PULSE(0 1.2 {period}n {edge}n {edge}n {}n {period}n)
Vd dd 0 PULSE(0 1.2 {}n {edge}n {edge}n {}n {}n)
Rd dd d {}k
Cd d 0 100f
Rq q 0 100k
.tran {scale}n {}n
.end\n",
                ns(4980),
                ns(9800),
                ns(9980),
                ns(20000),
                1.4 * k,
                ns(60000)
            ),
        );
        // Reverse the pins for hold. The direct ramp departs at 1/3 Vdd
        // instead of arriving at 2/3, so subtract that time from the limit
        // to give both checks the same exact slack.
        let ramp = 20. * k;
        let pins = |setup: f64| {
            let hold = setup - ramp / 3.;
            format!(
                r#"{{"schema_version":3,"structure":{{"timing_max_step_ps":{cap},"settings":{{"vdd":"vdd"}},
"ports":{{"a2d":[{{"port":"ck","node":"ck"}},{{"port":"d","node":"d"}}],"d2a":[{{"port":"q","node":"q"}}]}}}},
"checks":{{"setup_hold":[{{"name":"cap","data":"d","clock":"ck","setup_ps":{setup},"hold_ps":10}},
                        {{"name":"rev","data":"ck","clock":"d","hold_ps":{hold}}}]}}}}"#
            )
        };
        b.put("map.json", &pins(setup));
        let verify = |threads: &str| {
            let out = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&b.0)
                .env("RAYON_NUM_THREADS", threads)
                .args(["cosim", "d.sp", "dut.sv", "--top", "dut"])
                .args(["--connect", "map.json", "--digital-backend", "icarus"])
                .args(["--verify-timing", "--no-wave", "--json"])
                .args(["--threads", threads])
                .output()
                .unwrap();
            assert_eq!(out.status.code(), Some(5), "{out:?}");
            // Compare every byte except the thread count in provenance.
            String::from_utf8(out.stdout).unwrap().replacen(
                &format!("\"threads\":{threads}"),
                "\"threads\":1",
                1,
            )
        };
        let single = verify("1");
        assert_eq!(single, verify("4"));
        let r = json::parse(&single);

        // Closed-form time in ps to reach 2/3 Vdd after a linear ramp into RC.
        let tau = 140. * k;
        let arrival = tau * (3. * tau / ramp * (ramp / tau).exp_m1()).ln();
        let exact = (200. * k + ramp * 2. / 3. - arrival - setup) * 1e-12;
        assert!(exact < 0.);
        for name in ["cap_physical_setup", "rev_physical_hold"] {
            let c = check(&r, name);
            let margin = c["margin"].number();
            assert!(margin > 0., "{c:?}");
            assert!(c["uncertainty_s"].number() >= margin - exact, "{c:?}");
            assert_eq!(c["status"].string(), "INCONCLUSIVE");
        }
        assert_eq!(check(&r, "cap_physical_hold")["status"].string(), "PASS");
        b.cosim(
            &pins(30. * k),
            "icarus",
            &["--verify-timing", "--no-wave"],
            0,
        );
    }
}

#[test]
fn verified_sweep_matches_each_standalone_setup_check() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    b.put(
        "d.sp",
        include_str!("../../../../tests/fixtures/issues/1349/d.sp"),
    );
    b.put(
        "dut.sv",
        include_str!("../../../../tests/fixtures/issues/1349/d.sv"),
    );
    let map = include_str!("../../../../tests/fixtures/issues/1349/m.json");
    let flags = ["--tick", "10fs", "--verify-timing", "--sweep"];
    let sweep = b.cosim(map, "icarus", &flags, 5);
    assert_eq!(sweep["status"].string(), "INCONCLUSIVE");
    assert_eq!(sweep["checks"].array().len(), 4);
    let table = &sweep["runs"].array()[0]["table"];
    assert_eq!(table["rows"].array().len(), 2);
    let plain = b.cosim(map, "icarus", &["--tick", "10fs", "--sweep"], 0);
    let original = &plain["runs"].array()[0]["table"];
    for (point, rr, exit) in [(0, "rr=1k", 5), (1, "rr=0.98k", 0)] {
        let single = b.cosim(
            map,
            "icarus",
            &["--tick", "10fs", "--verify-timing", "--set", rr],
            exit,
        );
        for name in ["cap_physical_setup", "cap_wire_setup"] {
            let expected = check(&single, name);
            let actual = sweep["checks"]
                .array()
                .iter()
                .find(|c| c["point"].number() == point as f64 && c["name"].string() == name)
                .unwrap();
            assert_eq!(actual["status"].string(), expected["status"].string());
            for key in ["margin", "uncertainty_s"] {
                assert_eq!(actual[key].number(), expected[key].number());
            }
            let col = table["columns"]
                .array()
                .iter()
                .position(|c| c["name"].string() == format!("timing_{name}_uncertainty_s"))
                .unwrap();
            assert_eq!(
                table["rows"].array()[point].at(col),
                expected["uncertainty_s"].number()
            );
        }
        for i in [1, 2] {
            let hashes = |t: &Json| {
                let row = t["rows"].array()[point].array();
                row[row.len() - i].string().to_owned()
            };
            assert_eq!(hashes(table), hashes(original));
        }
    }
    let args = [
        "cosim",
        "d.sp",
        "dut.sv",
        "--top",
        "dut",
        "--connect",
        "map.json",
        "--digital-backend",
        "icarus",
    ];
    let args = [&args[..], &flags].concat();
    let csv = b.run(&args, 5);
    let rows = std::str::from_utf8(&csv.stdout).unwrap();
    assert_eq!(rows.lines().count(), 3);
    assert!(rows.starts_with("rr,point,"));
    assert!(rows.contains("timing_cap_physical_setup_uncertainty_s"));
    assert!(
        String::from_utf8_lossy(&csv.stderr).contains("point 0: cap_physical_setup: INCONCLUSIVE")
    );
    let optional = map.replace(
        r#""setup_ps":116.41"#,
        r#""setup_ps":116.41,"report_only":true"#,
    );
    let report = b.cosim(&optional, "icarus", &flags, 0);
    assert_eq!(
        check(&report, "cap_wire_setup")["status"].string(),
        "INCONCLUSIVE"
    );
    for missing in [
        r#""timing_max_step_ps":500,"#,
        r#""setup_hold":[{"name":"cap","data":"d","clock":"ck","setup_ps":116.41}]"#,
    ] {
        b.put("map.json", &map.replace(missing, ""));
        let error = b.run(&args, 3);
        assert!(String::from_utf8_lossy(&error.stderr)
            .contains("--verify-timing requires checks and structure.timing_max_step_ps"));
    }
}

#[test]
fn issue_964_capture_waits_for_a_valid_level_even_on_a_runt() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    // The clock reaches 0.6 V at 10 ps. Data leaves the band at 12.2 ps.
    for data in [
        "PWL(0 0.5 12p 0.5 13p 1)",
        "PWL(0 1 8p 1 9p 0.5 12p 0.5 13p 1)",
        "PWL(0 0 8p 0 9p 0.5 12p 0.5 13p 0)",
    ] {
        deck(&b, data, CLOCK);
        let report = b.cosim(&map(SETUP), "icarus", &[], 1);
        let setup = check(&report, "test_physical_setup");
        assert_eq!(setup["status"].string(), "FAIL");
        ps(&setup["value"], -2.2);
        ps(&setup["margin"], -3.2);
    }
    deck(&b, "0.5", CLOCK);
    let report = b.cosim(&map(SETUP), "icarus", &[], 5);
    assert_eq!(
        check(&report, "test_physical_setup")["reason"].string(),
        "data in transition at stop"
    );
}

#[test]
fn quiet_no_capture_runt_and_stop_window() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    deck(&b, "0", CLOCK);
    let r = b.cosim(&map(SETUP), "icarus", &[], 0);
    for c in r["checks"].array() {
        assert_eq!(c["reason"].string(), "quiet")
    }
    b.cosim(
        &map(SETUP).replace("hold_ps\":1", "hold_ps\":45"),
        "icarus",
        &[],
        5,
    );
    deck(&b, "0", "0");
    b.cosim(&map(SETUP), "icarus", &[], 5);
    deck(&b, "PWL(0 0 2p 0 3p 0.59 4p 0)", CLOCK);
    let r = b.cosim(&map(SETUP), "icarus", &[], 0);
    assert_eq!(check(&r, "test_physical_setup")["reason"].string(), "quiet");
    let runt = &r["summary"]["timing"].array()[0]["runts"].array()[0];
    assert!((runt["peak_v"].number() - 0.59).abs() < 1e-8, "{runt:?}");
    assert!(runt["duration_s"].number() > 0.);
}
#[test]
fn coincidence_only_hold_files_and_non_binding() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    deck(&b, CLOCK, CLOCK);
    let r = b.cosim(&map(SETUP), "icarus", &[], 1);
    for d in ["physical", "wire"] {
        ps(&check(&r, &format!("test_{d}_hold"))["margin"], -1.);
        assert_eq!(
            check(&r, &format!("test_{d}_setup"))["status"].string(),
            "PASS"
        );
    }
    for f in ["cosim.events", "cosim.zwf"] {
        assert!(!b.read(f).is_empty());
    }
    b.cosim(
        &map(SETUP).replace("\"checks\":", r#""report":{"report_only":true},"checks":"#),
        "icarus",
        &[],
        0,
    );
}
#[test]
fn coincident_hold_after_more_than_five_captures_in_transition() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    // Data crosses 0.4 V at 20 ps and 0.6 V at 30 ps. The six rising
    // clock crossings run from 25 through 30 ps, including that arrival.
    deck(
        &b,
        "PWL(0 0 50p 1)",
        "PWL(0 0 24.7p 0 25.2p 1 25.4p 0 25.7p 0 26.2p 1 26.4p 0 \
             26.7p 0 27.2p 1 27.4p 0 27.7p 0 28.2p 1 28.4p 0 \
             28.7p 0 29.2p 1 29.4p 0 29.7p 0 30.2p 1 30.4p 0)",
    );
    let m = map(&SETUP.replace(r#""setup_ps":1,"#, ""));
    let r = b.cosim(&m, "icarus", &[], 1);
    ps(&check(&r, "test_physical_hold")["value"], 0.);
    let physical = &r["summary"]["timing"].array()[0]["physical"];
    assert_eq!(physical["worst"].array()[0]["cycle"].number(), 6.);
}

#[test]
fn near_departure_far_arrival_and_mid_transition() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    deck(&b, "PWL(0 0 4p 0 24p 1)", CLOCK);
    let r = b.cosim(&map(SETUP), "icarus", &[], 0);
    ps(&check(&r, "test_physical_hold")["margin"], 1.);
    ps(&check(&r, "test_wire_hold")["margin"], 5.);
    deck(&b, "PWL(0 0 10p 1 11p 1 21p 0)", "PWL(0 0 15.4p 0 16.4p 1)");
    let r = b.cosim(&map(SETUP), "icarus", &[], 1);
    ps(&check(&r, "test_physical_setup")["margin"], -2.);
}
#[test]
fn inverted_receiver_uses_dut_clock() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    b.put("rx.vams","connectmodule rx(input electrical a, output logic q); analog begin if (V(a) < 0.2) q = 1; if (V(a) > 0.8) q = 0; end endconnectmodule\n");
    deck(
        &b,
        "PWL(0 0 0.4p 0 1.4p 1)",
        "PWL(0 0 4.2p 0 5.2p 1 14.2p 1 15.2p 0)",
    );
    let m = map(SETUP)
        .replace(r#""settings":{"high_ratio":0.6,"low_ratio":0.4},"#, "")
        .replace(r#""node":"out""#, r#""node":"out","high_ratio":0.6"#)
        .replace("\"ports\":", r#""connectmodules":["rx.vams"],"ports":"#)
        .replace("\"node\":\"c\"", r#""node":"c","connectmodule":"rx""#);
    let r = b.cosim(&m, "icarus", &[], 0);
    for domain in ["physical", "wire"] {
        ps(&check(&r, &format!("test_{domain}_setup"))["value"], 14.);
    }
}
#[test]
fn pulse_non_overlap_and_worst_five_survive_resume() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    deck(&b, "PULSE(0 1 1p 1p 1p 2p 7p)", "PULSE(0 1 3p 1p 1p 2p 7p)");
    let m = map(
        r#""pulse":[{"name":"pulse","signal":"data","high_ps":1}],"non_overlap":[{"name":"gap","a":"data","b":"clk","non_overlap_ps":0}]"#,
    );
    let r = b.cosim(
        &m,
        "icarus",
        &["--save-at", "25ps", "--save-state", "image"],
        1,
    );
    ps(&check(&r, "gap_physical_non_overlap_ab")["margin"], -1.2);
    ps(&check(&r, "pulse_physical_high")["margin"], 1.8);
    let rows = &r["summary"]["timing"].array()[0]["physical"]["worst"];
    assert_eq!(rows.array().len(), 5);
    let resumed = b.cosim(&m, "icarus", &["--restart", "image"], 1);
    assert_eq!(
        format!("{:?}", r["summary"]["timing"]),
        format!("{:?}", resumed["summary"]["timing"])
    );
}
#[test]
fn unknown_does_not_erase_last_known_bit() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    b.put("dut.sv","`timescale 1ps/1fs\nmodule dut(input a,output reg q);initial begin q=0;#1 q=1'bx;#1 q=1;end endmodule\n");
    let m = extended(&CHECK.replace("hold_ps", "setup_ps"));
    let r = b.cosim(&m, "icarus", &[], 0);
    ps(&check(&r, "edge_wire_setup")["value"], 3.);
}
#[test]
fn sar_decision_replay() {
    let Some(bundle) = std::env::var_os("ZAMS_OSDI_DIR") else {
        return;
    };
    assert!(std::process::Command::new("python3")
        .args([
            "-B",
            "tests/cosim/psp103/timing.py",
            env!("CARGO_BIN_EXE_zams")
        ])
        .arg(bundle)
        .status()
        .unwrap()
        .success());
}

#[test]
fn departure_counts_even_without_far_threshold_arrival() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    let m = map(SETUP).replace("hold_ps\":1", "hold_ps\":5");
    for data in ["PWL(0 0 11.5p 0 12.5p 0.5)", "PWL(0 1 11.5p 1 12.5p 0.5)"] {
        deck(&b, data, CLOCK);
        let r = b.cosim(&m, "icarus", &[], 1);
        let hold = check(&r, "test_physical_hold");
        assert_eq!(hold["status"].string(), "FAIL");
        ps(&hold["margin"], -2.7);
        let worst = &r["summary"]["timing"].array()[0]["physical"]["worst"];
        ps(&worst.array()[0]["slack_s"], -2.7);
    }
}

#[test]
fn non_overlap_includes_initial_and_unfinished_intervals() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    let m = map(r#""non_overlap":[{"name":"gap","a":"data","b":"clk","non_overlap_ps":0}]"#);
    for (a, b_phase, direction, expected) in [
        ("1", "1", "ab", -50.),
        ("PWL(0 1 4p 1 5p 0)", "1", "ab", -4.6),
        ("PWL(0 1 4p 1 5p 0 19p 0 20p 1)", CLOCK, "ba", -30.6),
    ] {
        deck(&b, a, b_phase);
        let r = b.cosim(&m, "icarus", &[], 1);
        for domain in ["physical", "wire"] {
            let c = check(&r, &format!("gap_{domain}_non_overlap_{direction}"));
            assert_eq!(c["status"].string(), "FAIL");
            if domain == "physical" {
                ps(&c["margin"], expected);
            }
        }
    }
}

#[test]
fn non_overlap_starts_between_thresholds_at_time_zero_2033() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    b.put("dut.sv", "module dut(input a, b); endmodule\n");
    let m = r#"{"schema_version":3,"structure":{"settings":{"low_ratio":0.3,"high_ratio":0.7},
        "ports":{"a2d":[{"port":"a","node":"a"},{"port":"b","node":"b"}]}},
        "checks":{"non_overlap":[{"name":"ph","a":"a","b":"b","non_overlap_ps":5}]}}"#;
    // A reaches low at 101.4 ps. B reaches high later, but its departure
    // from low is already visible at startup or 1/21 ps into the control.
    for (start, departure, exit) in [
        ("0.5 110p 0.5", 0., 1),
        ("0.29 1p 0.5 110p 0.5", 1. / 21., 1),
        // Resolving low first discards the initial transition.
        ("0.5 1p 0 110p 0", 110.6, 0),
    ] {
        b.put(
            "d.sp",
            &format!(
                "Two clock phases
Vdd vdd 0 1
Va a 0 PWL(0 1 100p 1 102p 0 300p 0 302p 1 400p 1 402p 0)
Vb b 0 PWL(0 {start} 112p 1 200p 1 202p 0 450p 0 452p 1)
.tran 1p 600p
.end\n"
            ),
        );
        let r = b.cosim(m, "icarus", &["--max-step", "1p", "--no-wave"], exit);
        let gap = check(&r, "ph_physical_non_overlap_ab");
        assert_eq!(
            gap["status"].string(),
            if exit == 1 { "FAIL" } else { "PASS" }
        );
        ps(&gap["value"], departure - 101.4);
        assert_eq!(
            check(&r, "ph_wire_non_overlap_ab")["status"].string(),
            "PASS"
        );
    }
}

#[test]
fn falling_runt_peak_is_volts_on_a_non_unit_rail() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    deck(&b, "PWL(0 1.2 2p 1.2 3p 0.65 4p 1.2)", CLOCK);
    let source = String::from_utf8(b.read("d.sp")).unwrap();
    b.put("d.sp", &source.replace("Vdd vdd 0 1", "Vdd vdd 0 1.2"));
    let r = b.cosim(&map(SETUP), "icarus", &[], 0);
    let runt = &r["summary"]["timing"].array()[0]["runts"].array()[0];
    assert!((runt["peak_v"].number() - 0.65).abs() < 1e-8, "{runt:?}");
}

#[test]
fn verification_refines_adaptive_steps_below_the_cap() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    rc_deck(&b, 10);
    let m = map(SETUP)
        .replace("step_ps\":0.1", "step_ps\":10")
        .replace("setup_ps\":1", "setup_ps\":13.5");
    // Exact ramp response gives 13.4721 ps. The coarse mesh alone passes.
    let r = b.cosim(
        &m,
        "icarus",
        &[
            "--verify-timing",
            "--save-at",
            "45ps",
            "--save-state",
            "image",
        ],
        5,
    );
    let c = check(&r, "test_physical_setup");
    assert_eq!(c["status"].string(), "INCONCLUSIVE");
    assert!(c["uncertainty_s"].number() > 1e-15);
    let resumed = b.cosim(&m, "icarus", &["--verify-timing", "--restart", "image"], 5);
    assert_eq!(
        check(&resumed, "test_physical_setup")["uncertainty_s"].number(),
        c["uncertainty_s"].number()
    );
}

fn capture(b: &Bench, data: &str, clock: &str, tick: &str, exit: i32) -> Json {
    b.put("dut.sv", "module dut(input data,clk); endmodule\n");
    b.put(
        "d.sp",
        &format!("Timing\nVdd vdd 0 1\nVd out 0 {data}\nVc c 0 {clock}\n.tran 1p 1800p\n.end\n"),
    );
    let m = r#"{"schema_version":3,"structure":{"settings":{"low_ratio":0.25,"high_ratio":0.75},
        "ports":{"a2d":[{"port":"clk","node":"c"},{"port":"data","node":"out"}]}},
        "checks":{"setup_hold":[{"name":"test","data":"data","clock":"clk","setup_ps":50,"hold_ps":0}]}}"#;
    b.cosim(m, "icarus", &["--tick", tick], exit)
}

#[test]
fn setup_hold_first_crossing_from_between_thresholds() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    let clock = "PWL(0 0 600p 0 620p 1)";
    for (data, expected) in [
        ("PWL(0 0.5 500.2p 0.5 700.2p 1)", -35.2),
        ("PWL(0 0.5 500p 0.5 700p 1)", -35.),
        ("PWL(0 0.5 500p 0.5 700p 0)", -35.),
    ] {
        for tick in ["1ps", "100fs"] {
            let r = capture(&b, data, clock, tick, 1);
            ps(&check(&r, "test_physical_setup")["margin"], expected);
        }
    }
}

#[test]
fn setup_hold_first_clock_from_between_thresholds() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    for tick in ["1ps", "100fs"] {
        let r = capture(
            &b,
            "PWL(0 0 585p 0 605p 1)",
            "PWL(0 0.5 515p 0.5 715p 1)",
            tick,
            1,
        );
        for domain in ["physical", "wire"] {
            assert_eq!(
                r["summary"]["timing"].array()[0][domain]["captures"].number(),
                1.
            );
            ps(&check(&r, &format!("test_{domain}_setup"))["margin"], -35.);
        }
    }
}

#[test]
fn setup_hold_departure_at_capture_uses_previous_arrival() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    // Arrive high at 540 ps, depart at 1500 ps and reach low at 1540 ps.
    let data = "PWL(0 0 525p 0 545p 1 1495p 1 1505p 0.5 1535p 0.5 1545p 0)";
    for (clock, lead) in [
        ("PWL(0 0 1484.5p 0 1504.5p 1)", 0.5),
        ("PWL(0 0 1485p 0 1505p 1)", 0.),
    ] {
        let r = capture(&b, data, clock, "1ps", 0);
        ps(&check(&r, "test_physical_setup")["margin"], 910. - lead);
        ps(&check(&r, "test_physical_hold")["margin"], lead);
    }
    // A capture just inside the transition must still wait for 1540 ps.
    let r = capture(&b, data, "PWL(0 0 1485.5p 0 1505.5p 1)", "1ps", 1);
    ps(&check(&r, "test_physical_setup")["margin"], -89.5);
}

fn enable_capture(b: &Bench, stimulus: &str, extra: &[&str], exit: i32) -> Json {
    b.put(
        "d.sp",
        "Timing\nVdd vdd 0 1\nRp pad 0 1k\nVc c 0 PWL(0 0 1500p 0 1502p 1)\n.tran 1p 1800p\n.end\n",
    );
    b.put(
        "dut.sv",
        &format!(
            "`timescale 1ps/1fs\nmodule dut(input clk,sense,output wire o,output reg oe);
            assign o=0; initial begin {stimulus} end endmodule\n"
        ),
    );
    let m = r#"{"schema_version":3,"structure":{"settings":{"low_ratio":0.25,"high_ratio":0.75},
        "ports":{"a2d":[{"port":"clk","node":"c"}],"io":[{"out":"o","oe":"oe","in":"sense","node":"pad"}]}},
        "checks":{"setup_hold":[{"name":"test","data":"oe","clock":"clk","setup_ps":50}]}}"#;
    b.cosim(m, "icarus", extra, exit)
}

#[test]
fn setup_hold_waits_for_a_valid_enable() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    for (change, expected) in [
        ("oe=1;", -43.),
        ("oe=1'bx; #30 oe=1;", -73.),
        ("oe=1'bz; #30 oe=1;", -73.),
    ] {
        let stimulus = format!("oe=1; #525 oe=0; #970 {change}");
        let mut baseline = None;
        for threads in ["1", "4", "8"] {
            let r = enable_capture(&b, &stimulus, &["--threads", threads], 1);
            let margin = &check(&r, "test_wire_setup")["margin"];
            ps(margin, expected);
            let bits = margin.number().to_bits();
            assert_eq!(*baseline.get_or_insert(bits), bits);
        }
    }
}

#[test]
fn setup_hold_unknown_enable_at_stop_is_inconclusive() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    let r = enable_capture(&b, "oe=0; #1495 oe=1'bx;", &[], 5);
    assert_eq!(
        check(&r, "test_wire_setup")["reason"].string(),
        "data in transition at stop"
    );
}

#[test]
fn setup_hold_enable_returning_to_the_same_level_survives_resume() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    let stimulus = "oe=0; #1495 oe=1'bz; #30 oe=0;";
    let first = enable_capture(
        &b,
        stimulus,
        &["--save-at", "1502ps", "--save-state", "cut"],
        1,
    );
    let resumed = enable_capture(&b, stimulus, &["--restart", "cut"], 1);
    for r in [&first, &resumed] {
        ps(&check(r, "test_wire_setup")["margin"], -73.);
    }
}
