use super::{json, success, Bench};

const CONFIG: &str = r#"{
  "views":{"top.core.pad":"rtl","top.core.pad.child":"svrnm","top.io":"veryl"},
  "ie_cards":{
    "*":{"vsup":1.8,"rhi":90,"rlo":100,"tr_ps":2,"tx_ps":5,"x_policy":"x"},
    "top.core":{"vsup":1.2,"rhi":40,"tfall_ps":0},
    "top.core.pad":{"rlo":50,"tx_ps":0,"x_policy":"snap"}
  }
}"#;

const AMSD: &str = "amsd {
    config inst=top.io view=veryl
    config inst=top.core.pad.child view=svrnm
    config inst=top.core.pad view=rtl
    ie vsup=1.8 rhi=90 rlo=100 tr_ps=2 tx_ps=5 x_policy=x
    ie scope=top.core vsup=1.2 rhi=40 tfall_ps=0
    ie scope=top.core.pad rlo=50 tx_ps=0 x_policy=snap
}";

#[test]
fn instance_ie_card_must_reach_a_boundary_pin() {
    let b = Bench::new();
    b.put("dut.sv", "module ctl(output q); assign q=1; endmodule");
    b.put(
        "dut.sp",
        "driver\nVdd vdd 0 1.2\n.subckt load a\nRload a 0 100\n.ends\nX1 n load\n.tran 1p 50p\n.end",
    );
    b.put(
        "views.json",
        r#"{"ie_cards":{"*":{"rhi":50},"top.X1":{"rhi":1000}}}"#,
    );
    b.put("amsd.cfg", "amsd { ie rhi=50; ie scope=top.X1 rhi=1000 }");
    let pin = r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"n"}]}}}"#;
    for config in ["views.json", "amsd.cfg"] {
        let run = || {
            b.cosim_top(
                "dut.sp",
                "ctl",
                &["--config", config, "--no-wave", "--probe", "v(n)"],
            )
        };
        for map in [
            pin.to_owned(),
            pin.replace(r#""port":"q""#, r#""port":"q","instance":"top.X10""#),
        ] {
            b.put("map.json", &map);
            let out = run();
            let err = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(3), "{config} {out:?}");
            assert!(
                err.contains("IE card") && err.contains("top.X1") && err.contains("boundary"),
                "{err}"
            );
        }
        // A relative child scope inherits the qualified instance's resistance.
        b.put(
            "map.json",
            &pin.replace(r#""port":"q""#, r#""port":"q","instance":"X1.pad""#),
        );
        assert_load_voltage(&success(run()), config);
    }
}

fn assert_load_voltage(out: &str, case: &str) {
    let pad: f64 = out
        .lines()
        .find_map(|s| s.strip_prefix("v(n) = "))
        .unwrap()
        .parse()
        .unwrap();
    assert!((pad - 1.2 / 11.).abs() < 1e-12, "{case} {pad}");
}

#[test]
fn ieee_design_matches_embedded_ie_card_to_relative_and_qualified_pins() {
    let b = Bench::new();
    b.put("dut.sv", "module dut(output q); assign q=1; endmodule");
    b.put(
        "c.cfg",
        "config c; design work.chip; default liblist spice; endconfig",
    );
    b.put(
        "d.scs",
        "simulator lang=spectre
subckt load a
Rl a 0 resistor r=100
ends load
Vdd vdd 0 vsource dc=1.2
X1 n load
tr tran stop=50p
amsd {
 ie rhi=50
 ie scope=chip.X1 rhi=1000
}",
    );
    let run = |instance: &str| {
        let map = r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{
            "d2a":[{"port":"q","node":"n","instance":"X1"}]}}}"#;
        b.put("map.json", &map.replace("X1", instance));
        b.cosim_top(
            "d.scs",
            "dut",
            &["--config", "c.cfg", "--no-wave", "--probe", "v(n)"],
        )
    };
    for instance in ["X1", "X1.pad", "chip.X1"] {
        assert_load_voltage(&success(run(instance)), instance);
    }
    for instance in ["X10", "top.X1"] {
        let out = run(instance);
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{instance} {out:?}");
        assert!(
            err.contains(r#"instance IE card "chip.X1" matches no boundary pins"#),
            "{instance} {err}"
        );
    }
}

pub(super) fn report_flags(format: &str) -> &'static [&'static str] {
    match format {
        "json" => &["--json"],
        "table" => &["--format", "table"],
        _ => panic!("unexpected format {format}"),
    }
}

fn mapped_report(b: &Bench, format: &str, config: &str) -> std::process::Output {
    b.run(
        &[
            &[
                "cosim",
                "--connect",
                "map.json",
                "--config",
                config,
                "--ie-report",
            ][..],
            report_flags(format),
        ]
        .concat(),
    )
}

#[test]
fn matching_ie_card_does_not_hide_an_unmatched_card() {
    let b = Bench::new();
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[
            {"port":"drive","node":"a","instance":"top.core"}
        ]}}}"#,
    );
    for config in [CONFIG, AMSD] {
        b.put("views.cfg", config);
        let out = mapped_report(&b, "json", "views.cfg");
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{err}");
        assert!(
            json::parse(std::str::from_utf8(&out.stdout).unwrap())["runs"]
                .array()
                .is_empty()
        );
        assert!(
            err.contains(r#"IE card "top.core.pad" matches no boundary pins"#),
            "{err}"
        );
    }
}

#[test]
fn a2d_pin_inherits_its_instance_ie_card() {
    let b = Bench::new();
    b.put(
        "views.json",
        r#"{"ie_cards":{"top.core":{"low_ratio":0.2,"tx_ps":3}}}"#,
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[
            {"port":"sense","node":"a","instance":"core.rx"}
        ]}}}"#,
    );
    let report = success(mapped_report(&b, "json", "views.json"));
    let doc = json::parse(&report);
    let pin = &doc["summary"]["boundaries"].array()[0];
    assert_eq!(pin["kind"].string(), "E2L");
    assert_eq!(pin["low_ratio"].number(), 0.2);
    assert_eq!(pin["tx_s"].number(), 3e-12);
}

#[test]
fn v060_ie_report_json_and_amsd_agree_on_inheritance_and_boundary_order() {
    let b = Bench::new();
    b.put("views.json", CONFIG);
    b.put("views.amsd", AMSD);
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "d2a":[{"port":"drive","nodes":["a","b"],"instance":"top.core.pad.child"}],
        "a2d":[{"port":"sense","node":"c","instance":"top.io"}]
    }}}"#,
    );
    let report = |format: &str, config: &str| {
        let standalone =
            success(b.run(&[&["cosim", "--ie-report", config][..], report_flags(format)].concat()));
        let mapped = success(mapped_report(&b, format, config));
        (standalone, mapped)
    };
    let table = report("table", "views.json");
    assert_eq!(table, report("table", "views.amsd"));
    assert!(table
        .0
        .starts_with("IE dry-run instances=4\ninstance=* view=spice "));
    assert!(table
        .1
        .starts_with("ACMI dry-run boundaries=3\nL2E port=drive[0] "));
    let docs = report("json", "views.json");
    assert_eq!(docs, report("json", "views.amsd"));
    let config = json::parse(&docs.0);
    let map = json::parse(&docs.1);
    for doc in [&config, &map] {
        assert_eq!(doc["schema"].string(), "zams.result/3");
    }
    let instances = config["summary"]["instances"].array();
    let views: Vec<_> = instances
        .iter()
        .map(|r| (r["instance"].string(), r["view"].string()))
        .collect();
    assert_eq!(
        views,
        [
            ("*", "spice"),
            ("top.core", "spice"),
            ("top.core.pad", "rtl"),
            ("top.core.pad.child", "svrnm"),
            ("top.io", "veryl"),
        ]
    );
    let pins = map["summary"]["boundaries"].array();
    assert_eq!(pins.len(), 3);
    for (pin, (kind, port, node, scope)) in pins.iter().zip([
        ("L2E", "drive[0]", "a", 3),
        ("L2E", "drive[1]", "b", 3),
        ("E2L", "sense", "c", 4),
    ]) {
        assert_eq!(
            (
                pin["kind"].string(),
                pin["port"].string(),
                pin["node"].string()
            ),
            (kind, port, node)
        );
        for key in ["instance", "x_policy"] {
            assert_eq!(pin[key].string(), instances[scope][key].string());
        }
        for key in ["vsup", "rhi", "rlo", "trise_s", "tfall_s", "tx_s"] {
            assert_eq!(
                pin[key].number(),
                instances[scope][key].number(),
                "{port} {key}"
            );
        }
    }
    for (pin, expected, policy) in [
        (&pins[0], [1.2, 40., 50., 2e-12, 0., 0.], "snap"),
        (&pins[2], [1.8, 90., 100., 2e-12, 2e-12, 5e-12], "x"),
    ] {
        assert_eq!(
            ["vsup", "rhi", "rlo", "trise_s", "tfall_s", "tx_s"].map(|key| pin[key].number()),
            expected
        );
        assert_eq!(pin["x_policy"].string(), policy);
    }
    assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.zwf").exists());
}

#[test]
fn issue_1003_receiver_delay_is_invalid_on_outputs_but_can_be_inherited() {
    let b = Bench::new();
    b.put("dut.sp", "driver\nVdd vdd 0 1\nR1 q 0 1k\n.tran 1p 10p");
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule sar(input d,output q); assign q=d; endmodule",
    );
    let map = r#"{"schema_version":3,"structure":{
        "settings":{"vdd":"vdd","tx_ps":2},
        "rules":{"shared":{"tx_x_ps":3}},
        "ports":{"d2a":[{"port":"q","node":"q","rule":"shared"}],
                 "a2d":[{"port":"d","node":"vdd","rule":"shared"}]}}}"#;
    let report = ["cosim", "--ie-report", "--connect", "map.json", "--json"];
    for field in ["tx_ps", "tx_x_ps"] {
        for value in [0, 300] {
            b.put(
                "map.json",
                &map.replacen(
                    r#""port":"q""#,
                    &format!(r#""port":"q","{field}":{value}"#),
                    1,
                ),
            );
            for output in [b.run(&report), b.cosim("dut.sp", &["--no-wave"])] {
                let err = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(3), "{err}");
                assert!(err.contains("d2a port q") && err.contains(field), "{err}");
            }
        }
    }
    b.put("map.json", map);
    let doc = json::parse(&success(b.run(&report)));
    let pins = doc["summary"]["boundaries"].array();
    assert_eq!(pins[0]["kind"].string(), "L2E");
    assert_eq!(pins[0]["tx_s"].number(), 0.);
    assert_eq!(pins[0]["tx_x_s"].number(), 0.);
    assert_eq!(pins[1]["kind"].string(), "E2L");
    assert_eq!(pins[1]["tx_s"].number(), 2e-12);
    assert_eq!(pins[1]["tx_x_s"].number(), 3e-12);
}

#[test]
fn issue_1930_pin_overrides_require_the_matching_direction() {
    let b = Bench::new();
    b.put("dut.sp", "pins\nVdd vdd 0 1\nR1 q 0 1k\n.tran 1p 10p\n.end");
    b.put(
        "dut.sv",
        "module sar(input a, output q); assign q=a; endmodule",
    );
    let map = r#"{"schema_version":3,"structure":{
        "settings":{"vdd":"vdd","tr_ps":0,"min_span_v":0.1},
        "rules":{"shared":{"rz":1000,"x_policy":"snap"}},
        "ports":{"a2d":[{"port":"a","node":"vdd","rule":"shared"}],
                 "d2a":[{"port":"q","node":"q","rule":"shared"}]}}}"#;
    let report = ["cosim", "--ie-report", "--connect", "map.json"];
    for (direction, pin, field, value) in [
        ("a2d", "a", "rz", "1000"),
        ("a2d", "a", "rz", r#""inf""#),
        ("a2d", "a", "rhi", "50"),
        ("a2d", "a", "rlo", "50"),
        ("a2d", "a", "r_on", "50"),
        ("a2d", "a", "r_off", "1000"),
        ("a2d", "a", "tr_ps", "0"),
        ("a2d", "a", "trise_ps", "50"),
        ("a2d", "a", "tfall_ps", "50"),
        ("a2d", "a", "t_rise", "0"),
        ("a2d", "a", "t_fall", "0"),
        ("d2a", "q", "low_ratio", "0.1"),
        ("d2a", "q", "high_ratio", "0.99"),
        ("d2a", "q", "min_span_v", "0"),
        ("d2a", "q", "x_policy", r#""x""#),
    ] {
        let port = format!(r#""port":"{pin}""#);
        b.put(
            "map.json",
            &map.replace(&port, &format!(r#"{port},"{field}":{value}"#)),
        );
        for out in [b.run(&report), b.cosim("dut.sp", &["--no-wave"])] {
            let err = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(3), "{err}");
            assert!(
                err.contains(&format!("{direction} port {pin}: {field} requires")),
                "{err}"
            );
        }
    }
    b.put("map.json", map);
    success(b.run(&report));
    b.deterministic_recording(&[]);
}

#[test]
fn issue_1930_inferred_inputs_and_outputs_use_the_same_pin_checks() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "module sar(input logic a, output logic q, input real r); endmodule",
    );
    for (pin, setting) in [("a", "rz"), ("q", "min_span_v"), ("r", "r_on")] {
        b.put("map.json", &format!(r#"{{"schema_version":4,"structure":{{"ports":{{"acmi":[{{"port":"{pin}","node":"n","{setting}":1}}]}}}}}}"#));
        let out = b.run(&[
            "cosim",
            "--ie-report",
            "--connect",
            "map.json",
            "--sv",
            "dut.sv",
            "--top",
            "sar",
        ]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{err}");
        assert!(
            err.contains(&format!("port {pin}: {setting} requires")),
            "{err}"
        );
    }
}

#[test]
fn v060_ie_report_rejects_invalid_inherited_thresholds_before_output() {
    let b = Bench::new();
    b.put(
        "bad.json",
        &CONFIG.replace(r#""rlo":50"#, r#""low_ratio":0.9"#),
    );
    for format in ["table", "json"] {
        let out = b.run(
            &[
                &["cosim", "--ie-report", "bad.json"][..],
                report_flags(format),
            ]
            .concat(),
        );
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{out:?}");
        assert_eq!(out.stdout.is_empty(), format == "table");
        assert!(
            error.contains("top.core.pad") && error.contains("low_ratio < high_ratio"),
            "{error}"
        );
    }
}

#[test]
fn issue_1376_absolute_thresholds_require_a_fixed_supply() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "Ramp\nVdd vdd 0 1.2\nVin in 0 PWL(0 0 10n 1.2)\nR1 q 0 1k\n.tran 10p 10n\n.end",
    );
    b.put(
        "dut.sv",
        "module sar(input a, output q); assign q=a; endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "a2d":[{"port":"a","node":"in"}],"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    let run = |card: &str| {
        b.put("c.cfg", &format!("amsd {{\n ie scope=* {card}\n}}\n"));
        b.cosim(
            "dut.sp",
            &["--config", "c.cfg", "--digital-backend", "icarus"],
        )
    };
    for card in ["vlo=0.3 vhi=0.9", "vsup=auto vhi=0.9"] {
        let out = run(card);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            out.status.code() == Some(3) && err.contains("vsup"),
            "{out:?}"
        );
    }
    for card in [
        "vsup=1.2 vlo=0.3 vhi=0.9",
        "vsup=1.8 vlo=0.3 vhi=0.9",
        "low_ratio=0.25 high_ratio=0.75",
    ] {
        success(run(card));
        let edges = super::edges(&b.bytes("cosim.events"), "a");
        assert_eq!(edges.len(), 1);
        assert!(
            (edges[0].0 - 7500.).abs() < 1e-6 && edges[0].1 == 1,
            "{edges:?}"
        );
    }
}
