//! Verify the elaborated connection report and actual release behavior.
use std::{fs, path::PathBuf, process::Command};

#[path = "../../../zams-solve/tests/support/json.rs"]
pub mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

struct Design(PathBuf);

impl Design {
    fn new(ports: &str, elements: &str) -> Self {
        let dir = Self(test_dir::create("cosim-auto"));
        dir.ports(ports);
        dir.deck(elements);
        dir
    }

    fn ports(&self, ports: &str) {
        fs::write(self.0.join("dut.sv"), format!(
            "// module dut(input bogus);\nmodule other(input ignored); endmodule\nmodule dut({ports}); endmodule"
        )).unwrap();
    }

    fn deck(&self, elements: &str) {
        fs::write(
            self.0.join("deck.sp"),
            format!("auto-connect\nVdd dd 0 1.2\n{elements}\n.tran 1p 10p\n.end\n"),
        )
        .unwrap();
    }

    fn report(&self, map: &str, format: &str, success: bool) -> String {
        fs::write(self.0.join("map.json"), map).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args([
                "cosim",
                "--ie-report",
                "--connect",
                "map.json",
                "--netlist",
                "deck.sp",
                "--sv",
                "dut.sv",
                "--top",
                "dut",
            ])
            .args(if format == "json" {
                &["--json"][..]
            } else {
                &["--format", "table"]
            })
            .output()
            .unwrap();
        assert_eq!(out.status.success(), success, "{out:?}");
        if success {
            String::from_utf8(out.stdout).unwrap()
        } else {
            assert_eq!(out.stdout.is_empty(), format != "json", "{out:?}");
            String::from_utf8(out.stderr).unwrap()
        }
    }
}

impl Drop for Design {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn v2_domain_defaults_and_specific_v1_keys_are_order_independent() {
    let d = Design::new("output logic a, b", "Ra a 0 1k\nRb b 0 1k");
    let map = r#"{"schema_version":3,"structure":{"domains":{"core":{
        "vdd":"dd","vss":0,"mode":"logic","r_on":31,"r_off":2500,
        "t_rise":2e-12,"t_fall":3e-12}},"settings":{"domain":"core"},"ports":{
        "d2a":[{"port":"b","node":"b","rhi":40,"rz":"inf"},
               {"port":"a","node":"a","tfall_ps":4}]}}}"#;
    let report = d.report(map, "json", true);
    let reordered = map
        .replace(r#""schema_version":3,"#, "")
        .replace(r#""structure":"#, r#""schema_version": 3, "structure":"#);
    assert_eq!(report, d.report(&reordered, "json", true));
    let doc = json::parse(&report);
    assert_eq!(doc["summary"]["connect_summary"]["explicit"].number(), 2.);
    let [b, a] = doc["summary"]["boundaries"].array() else {
        panic!("{report}")
    };
    assert_eq!(b["port"].string(), "b");
    assert_eq!(b["rz"].string(), "inf");
    assert_eq!(b["r_off"].number(), 2500.);
    assert_eq!((b["rhi"].number(), b["rlo"].number()), (40., 31.));
    assert_eq!(b["tfall_s"].number(), 3e-12);
    assert_eq!(a["domain"].string(), "core");
    assert_eq!(a["vdd"].string(), "dd");
    assert_eq!(a["r_on"].number(), 31.);
    assert_eq!(a["rz"].number(), 2500.);
    assert_eq!(a["trise_s"].number(), 2e-12);
    assert_eq!(a["tfall_s"].number(), 4e-12);
    let table = d.report(map, "table", true);
    assert!(table.contains("auto_connected=0 explicit=2"));
    assert!(table.contains("rz=inf r_off=2500"));
}

const AUTO: &str = r#"{"schema_version":3,"structure":{"auto_connect":true,
    "domains":{"core":{"vdd":1.2,"vss":"0","rz":"inf","r_on":80}},"ports":{
    "a2d":[{"port":"GND","node":"0"},{"port":"manual","node":"override"}]}}}"#;

#[test]
fn exact_case_bus_and_explicit_pins_have_reproducible_order() {
    let d = Design::new("input GND, Vss, manual, Ready, output [2:0] data, output Z, A",
        "R1 DATA_2 0 1k\nR2 data[0] 0 1k\nR3 DATA_1 0 1k\nR4 a 0 1k\nR5 Z 0 1k\nR6 READY 0 1k\nR7 override 0 1k\nR8 vss 0 1k");
    let report = d.report(AUTO, "json", true);
    d.ports("output A, Z, output logic [2:0] data, input Ready, manual, GND, Vss");
    d.deck("R8 vss 0 1k\nR7 override 0 1k\nR6 READY 0 1k\nR5 Z 0 1k\nR4 a 0 1k\nR3 DATA_1 0 1k\nR2 data[0] 0 1k\nR1 DATA_2 0 1k");
    assert_eq!(report, d.report(AUTO, "json", true));
    let doc = json::parse(&report);
    assert_eq!(
        doc["summary"]["connect_summary"]["auto_connected"].number(),
        7.
    );
    assert_eq!(doc["summary"]["connect_summary"]["explicit"].number(), 2.);
    let rows = doc["summary"]["boundaries"].array();
    assert_eq!(
        rows.iter().map(|r| r["port"].string()).collect::<Vec<_>>(),
        ["A", "Z", "data[0]", "data[1]", "data[2]", "GND", "manual", "Ready", "Vss"]
    );
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(
            row["connection"].string(),
            if matches!(i, 5 | 6) {
                "explicit"
            } else {
                "auto"
            }
        );
        assert_eq!(
            row["port_direction"].string(),
            if i < 5 { "output" } else { "input" }
        );
        assert_eq!(row["vdd"].number(), 1.2);
        assert_eq!(row["r_on"].number(), 80.);
        assert_eq!(row["rz"].string(), "inf");
    }
    assert_eq!(rows[2]["node"].string(), "data[0]");
    assert_eq!(rows[3]["node"].string().to_ascii_lowercase(), "data_1");
    assert_eq!(rows[5]["node"].string(), "0");
    assert_eq!(rows[6]["node"].string(), "override");
    assert_eq!(rows[8]["node"].string(), "vss");
}

#[test]
fn ambiguous_and_incomplete_buses_fail_as_one_sorted_diagnostic() {
    let d = Design::new(
        "output [1:0] bus, input unused",
        "Ra bus_0 0 1k\nRb bus[0] 0 1k",
    );
    let map = r#"{"schema_version":3,"structure":{"auto_connect":true}}"#;
    let first = d.report(map, "json", false);
    d.ports("input unused, output [1:0] bus");
    d.deck("Rb bus[0] 0 1k\nRa bus_0 0 1k");
    assert_eq!(first, d.report(map, "json", false));
    let issues = json::parse(first.split_once("COSIM-AUTO-CONNECT: ").unwrap().1);
    let [alias, missing, scalar] = issues.array() else {
        panic!("{first}")
    };
    assert_eq!(alias["code"].string(), "ambiguous");
    assert_eq!(alias["port"].string(), "bus[0]");
    assert_eq!(alias["candidates"].array().len(), 2);
    assert_eq!(missing["code"].string(), "unmatched");
    assert_eq!(missing["port"].string(), "bus[1]");
    assert_eq!(scalar["port"].string(), "unused");
}

#[test]
fn norton_and_wire_inouts_are_single_physical_pins() {
    let d = Design::new(
        "inout norton_net bias, inout wire pad",
        "R1 bias 0 1k\nR2 pad 0 1k",
    );
    let map = r#"{"schema_version":3,"structure":{"auto_connect":true,"settings":{"vdd":"dd"},"ports":{
        "acmi":[{"port":"bias","node":"bias","norton_net":true}]}}}"#;
    let doc = json::parse(&d.report(map, "json", true));
    let rows = doc["summary"]["boundaries"].array();
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0]["kind"].string(), "Bidir");
    assert_eq!(rows[0]["connection"].string(), "auto");
    assert_eq!(rows[1]["connection"].string(), "explicit");
    assert_eq!(rows[1]["mode"].string(), "norton_net");
    assert_eq!(rows[1]["port_direction"].string(), "inout");
}

#[test]
fn invalid_domain_defaults_and_noninteger_versions_are_rejected() {
    let d = Design::new("output p", "R1 p 0 1k");
    for bad in [
        r#""r_off":0"#,
        r#""r_on":-1"#,
        r#""rz":"Infinity""#,
        r#""r_off":"inf""#,
        r#""t_rise":-1"#,
        r#""t_fall":1e999"#,
        r#""mode":"oops""#,
        r#""norton_net":true,"mode":"logic""#,
    ] {
        let map = format!(
            r#"{{"schema_version":3,"structure":{{"domains":{{"io":{{"vdd":"dd","vss":"0",{bad}}}}},"auto_connect":true}}}}"#
        );
        d.report(&map, "json", false);
    }
    for version in ["2.0", "2e0", "3", r#""2""#] {
        let map = format!(r#"{{"schema_version":{version},"auto_connect":true}}"#);
        assert!(d.report(&map, "json", false).contains("schema_version"));
    }
}

#[test]
fn real_outputs_inherit_domain_resistance_and_check_mode() {
    let d = Design::new("output real bias", "R1 bias 0 1k");
    let map = r#"{"schema_version":3,"structure":{"auto_connect":true,
        "domains":{"analog":{"vdd":1.8,"mode":"real","r_on":125}}}}"#;
    let doc = json::parse(&d.report(map, "json", true));
    let pin = &doc["summary"]["boundaries"].array()[0];
    assert_eq!(pin["kind"].string(), "R2E");
    assert_eq!(pin["r_ohm"].number(), 125.);
    assert_eq!(pin["r_on"].number(), 125.);
    let error = d.report(&map.replace("real", "norton_net"), "json", false);
    assert!(
        error.contains("COSIM-MODE") && error.contains("bias"),
        "{error}"
    );
}

#[test]
fn released_outputs_are_open_or_form_a_finite_divider() {
    use zams_cli::xwf2::Reader;

    let d = Design::new("output wire p, q", "R1 dd p 1k\nR2 dd q 1k");
    fs::write(
        d.0.join("dut.sv"),
        "module dut(output wire p, q); assign p=1'bz; assign q=1'bz; endmodule",
    )
    .unwrap();
    fs::write(
        d.0.join("map.json"),
        r#"{"schema_version":3,"structure":{"auto_connect":true,
        "domains":{"io":{"vdd":"dd","r_off":1000}},"ports":{
        "d2a":[{"port":"p","node":"p","rz":"inf"}]}}}"#,
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&d.0)
        .args([
            "cosim",
            "--connect",
            "map.json",
            "--netlist",
            "deck.sp",
            "--sv",
            "dut.sv",
            "--top",
            "dut",
            "--wave-grid",
            "uniform",
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    let mut wave = Reader::open(fs::File::open(d.0.join("cosim.zwf")).unwrap()).unwrap();
    for (node, expected) in [("v(p)", 1.2), ("v(q)", 0.6)] {
        let index = wave.labels().iter().position(|name| name == node).unwrap();
        let values = wave.samples(index, 0..wave.rows()).unwrap();
        assert_eq!(values.len(), 11);
        for v in values {
            assert!((v - expected).abs() < 1e-8, "{node}: {v}");
        }
    }
}
