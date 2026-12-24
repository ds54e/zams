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
        let standalone = success(b.run(&["cosim", "--ie-report", config, "--format", format]));
        let mapped = success(b.run(&[
            "cosim",
            "--connect",
            "map.json",
            "--config",
            config,
            "--ie-report",
            "--format",
            format,
        ]));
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
        assert_eq!(doc["schema_version"].number(), 1.);
    }
    let instances = config["instances"].array();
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
    let pins = map["boundaries"].array();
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
    assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.xwf2").exists());
}

#[test]
fn v060_ie_report_rejects_invalid_inherited_thresholds_before_output() {
    let b = Bench::new();
    b.put(
        "bad.json",
        &CONFIG.replace(r#""rlo":50"#, r#""low_ratio":0.9"#),
    );
    for format in ["table", "json"] {
        let out = b.run(&["cosim", "--ie-report", "bad.json", "--format", format]);
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            error.contains("top.core.pad") && error.contains("low_ratio < high_ratio"),
            "{error}"
        );
    }
}
