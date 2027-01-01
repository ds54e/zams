//! Exercise the public map reader, SV inspection and recorded bit order.

use crate::wave_a::{installed, json, Bench};
use zams_cli::pdk_install::{hex, sha256_bytes};

const REPORT: &[&str] = &["cosim", "--ie-report", "--connect", "map.json", "--json"];
const SV: &[&str] = &[
    "--sv",
    "dut.sv",
    "--top",
    "dut",
    "--digital-backend",
    "icarus",
];
const DRIVE: &str = r#""d2a":[{"port":"q","node":"q"}]"#;

fn pins(version: u32, ports: &str) -> String {
    format!(r#"{{"schema_version":{version},"structure":{{"ports":{{{ports}}}}}}}"#)
}

fn reject(b: &Bench, map: &str, extra: &[&str], reason: &str) {
    b.put("map.json", map);
    let out = b.run(&[REPORT, extra].concat(), 3);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains(reason), "{map}: expected {reason}, got {err}");
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(doc["exit_code"].number(), 3.);
    assert!(
        matches!(&doc["summary"],json::Json::Object(o) if o.is_empty()),
        "partial report for {map}"
    );
    assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.zwf").exists());
}

#[test]
fn schema_migration_and_nested_fields_fail_closed() {
    let b = Bench::new();
    for version in [1, 2] {
        let map = format!(r#"{{"schema_version":{version},{DRIVE}}}"#);
        reject(&b, &map, &[], "/d2a -> /structure/ports/d2a");
        reject(&b, &pins(version, DRIVE), &[], "MAP-SCHEMA-V3");
    }
    for (map, reason) in [
        (r#"{"structure":{}}"#, "schema_version missing"),
        (r#"{"schema_version":3.0,"structure":{}}"#, "MAP-SCHEMA-V3"),
        (
            r#"{"schema_version":3,"structure":{"snapshots":[]}}"#,
            "MAP_SCHEMA_TOO_NEW",
        ),
        (
            r#"{"schema_version":4,"structure":{"a2d":[]}}"#,
            "MAP_UNKNOWN_KEY",
        ),
        (
            r#"{"schema_version":4,"structure":{"snapshots":[{"t":1,"probes":[]}]}}"#,
            "/structure/snapshots/0",
        ),
        (
            r#"{"schema_version":4,"structure":{},"power_domains":[{"rail":"vdd"},{"rail":"VDD"}]}"#,
            "/power_domains/1/rail",
        ),
        (r#"{"schema_version":4,"structure":{}}[]"#, "trailing data"),
    ] {
        reject(&b, map, &[], reason);
    }
}

#[test]
fn reject_ambiguous_bindings_and_empty_terminals() {
    let b = Bench::new();
    for (ports, reason) in [
        (
            r#""a2d":[{"port":"a","node":"n","n\u006fde":"x"}]"#,
            "duplicate connect map field",
        ),
        (
            r#""a2d":[{"port":"a","node":"n","nodes":["x"]}]"#,
            "choose one",
        ),
        (r#""d2a":[{"port":"q","nodes":[]}]"#, "nonempty nodes"),
        (
            r#""d2a":[{"port":"q","nodes":["a"," "]}]"#,
            "nonempty nodes",
        ),
        (
            r#""d2a":[{"port":"q[2]","node":"n"}]"#,
            "simple SV identifier",
        ),
        (
            r#""d2a":[{"port":"u..q","node":"n"}]"#,
            "simple SV identifier",
        ),
        (
            r#""d2a":[{"port":"q","node":"n"},{"port":"q","node":"m"}]"#,
            "duplicate SV port",
        ),
        (
            r#""a2d":[{"port":"a","node":"n"}],"a2d_real":[{"port":"a","node":"m"}]"#,
            "duplicate SV port",
        ),
        (
            r#""a2d":[{"port":"a","node":"n"}],"d2a":[{"port":"a","node":"n"}]"#,
            "COSIM-INOUT",
        ),
        (
            r#""host":[{"port":"p","width":1,"init":"0"}],"io_udn":[{"port":"p","nodes":["n"]}]"#,
            "duplicate SV port",
        ),
        (
            r#""d2a_real":[{"port":"d","node":"n","return":"","r_ohm":20}]"#,
            "empty node",
        ),
        (
            r#""a2d_real":[{"port":"d","node":"n","ref_node":" "}]"#,
            "empty node",
        ),
        (
            r#""a2d":[{"port":"d","node":"n","ref_node":"\t","vdiff_low":0,"vdiff_high":1}]"#,
            "empty node",
        ),
        (
            r#""d2a":[{"port":"q","node":"n","c_pad_f":1e-12}],"a2d":[{"port":"a","node":"n","pull_up_ohm":10}]"#,
            "duplicate map load owner",
        ),
        (
            r#""a2d":[{"port":"a","nodes":["n","n"],"c_pad_f":1e-12}]"#,
            "duplicate map load owner",
        ),
    ] {
        for version in [3, 4] {
            reject(&b, &pins(version, ports), &[], reason);
        }
    }
}

#[test]
fn pulse_aliases_cannot_replace_the_signal_or_limit() {
    let b = Bench::new();
    for fields in [
        r#""signal":"q","pin":"z","high_ps":1"#,
        r#""port":"z","signal":"q","low_ps":1"#,
        r#""signal":"q","high_ps":1,"min_high_ps":2"#,
        r#""signal":"q","min_low_ps":2,"low_ps":1"#,
    ] {
        let map = format!(
            r#"{{"schema_version":4,"structure":{{"ports":{{{DRIVE}}}}},"checks":{{"pulse":[{{"name":"test",{fields}}}]}}}}"#
        );
        reject(&b, &map, &[], "duplicate pulse");
    }
}

#[test]
fn invalid_thresholds_conductances_and_host_widths() {
    let b = Bench::new();
    for key in [
        "vth",
        "vhi",
        "vlo",
        "r_on",
        "r_off",
        "low_ratio",
        "high_ratio",
        "vdiff_low",
        "vdiff_high",
    ] {
        for value in ["1e999", "-1e999", "NaN", "Infinity"] {
            let ports = format!(r#""a2d":[{{"port":"a","node":"a","{key}":{value}}}]"#);
            let reason = if value.ends_with("999") {
                "finite"
            } else {
                "digits"
            };
            reject(&b, &pins(4, &ports), &[], reason);
        }
    }
    for (field, reason) in [
        (r#""vth":0.5"#, "unknown connect field"),
        (
            r#""low_ratio":0.6,"high_ratio":0.6"#,
            "low_ratio < high_ratio",
        ),
        (
            r#""ref_node":"n","vdiff_low":1,"vdiff_high":0"#,
            "vdiff_low < vdiff_high",
        ),
        (r#""r_on":1e-320"#, "positive finite resistance"),
        (r#""r_off":0"#, "positive finite resistance"),
        (r#""r_off":"inf""#, "digits"),
    ] {
        let ports = format!(r#""a2d":[{{"port":"a","node":"a",{field}}}]"#);
        reject(&b, &pins(3, &ports), &[], reason);
    }
    for (width, init, reason) in [
        (0, "", "host bits"),
        (2, "0", "host bits"),
        (1, "2", "0, 1, x or z"),
    ] {
        let ports = format!(r#""host":[{{"port":"a","width":{width},"init":"{init}"}}]"#);
        reject(&b, &pins(3, &ports), &[], reason);
    }
    let nodes = vec![r#""n""#; 257].join(",");
    let ports = format!(r#""io_udn":[{{"port":"p","nodes":[{nodes}]}}]"#);
    reject(&b, &pins(4, &ports), &[], "1..256");
}

#[test]
fn explicit_directions_and_declarations_are_checked_before_reporting_or_launch() {
    let b = Bench::new();
    let map = pins(3, DRIVE);
    for (sv, reason) in [
        ("module dut(input q); endmodule", "expected output for d2a"),
        ("module dut(output Q); endmodule", "case-sensitive"),
        (
            "module dut(output q, input q); endmodule",
            "duplicate port dut.q",
        ),
        (
            "module dut(q); input q; output q; endmodule",
            "duplicate direction",
        ),
        ("module dut(.q()); endmodule", "empty alias"),
        ("module dut(input a, output .q()); endmodule", "empty alias"),
        (
            "module dut(output q); endmodule module dut(input q); endmodule",
            "duplicate module dut",
        ),
        ("module dut(output [2:0] q); endmodule", "COSIM-WIDTH"),
        ("module dut(output [1:0][0:0] q); endmodule", "COSIM-WIDTH"),
        ("module dut(output [3:] q); endmodule", "COSIM-WIDTH"),
        (
            "module dut(output [18446744073709551615:0] q); endmodule",
            "overflowing packed range",
        ),
        (
            "module dut(output [340282366920938463463374607431768211456:0] q); endmodule",
            "overflowing packed range",
        ),
        (
            "module dut(output [4294967295:0][4294967295:0] q); endmodule",
            "overflowing packed range",
        ),
    ] {
        b.put("dut.sv", sv);
        reject(&b, &map, SV, reason);
        let run = b.run(
            &[
                "cosim",
                "d.sp",
                "dut.sv",
                "--connect",
                "map.json",
                "--top",
                "dut",
                "--digital-backend",
                "icarus",
                "--digital-bin",
                "./absent-peer",
            ],
            3,
        );
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            err.contains(reason) && !err.contains("starting"),
            "{sv}: {err}"
        );
    }
    b.put("dut.sv", "module dut(output q); endmodule");
    reject(
        &b,
        &pins(4, r#""a2d":[{"port":"q","node":"q"}]"#),
        SV,
        "expected input for a2d",
    );
    b.put("dut.sv", "module dut(input q); endmodule");
    reject(
        &b,
        &pins(4, r#""io_udn":[{"port":"q","node":"q"}]"#),
        SV,
        "COSIM-UDN-PORT",
    );
}

#[test]
fn hidden_element_width_cannot_wrap_a_bit_label() {
    let b = Bench::new();
    let max = i128::MAX;
    b.put(
        "dut.sv",
        &format!(
            "typedef logic [1:0] word_t; module dut(output word_t [{max}:{max}] q); endmodule"
        ),
    );
    reject(
        &b,
        &pins(4, r#""d2a":[{"port":"q","nodes":["a","b"]}]"#),
        SV,
        "packed bit index overflow",
    );
}

#[test]
fn aliases_check_selected_indices_direction_and_width() {
    let b = Bench::new();
    let map = pins(4, r#""acmi":[{"port":"q","nodes":["x","y"]}]"#);
    for (decl, select, valid) in [
        ("[7:4]", "5:4", true),
        ("[7:4]", "4:5", false),
        ("[7:4]", "8:7", false),
        ("[7:4]", "7:5", false),
        ("[7:4]", "5", false),
        ("[7:4]", "340282366920938463463374607431768211456", false),
        ("[-2:1]", "-2:-1", true),
        ("[-2:1]", "-3:-2", false),
        ("[0:3]", "2 +: 2", true),
        ("[0:3]", "3 +: 2", false),
        ("[0:3]", "0 -: 2", false),
        ("[0:3]", "1 -: 0", false),
    ] {
        b.put(
            "dut.sv",
            &format!("module dut(.q(data[{select}])); output {decl} data; endmodule"),
        );
        if valid {
            b.put("map.json", &map);
            b.run(&[REPORT, SV].concat(), 0);
        } else {
            reject(&b, &map, SV, "COSIM-WIDTH: invalid select");
        }
    }
    b.put(
        "dut.sv",
        "module dut(.q({data[4],en})); output [3:0] data; output en; endmodule",
    );
    reject(&b, &map, SV, "invalid select [4]");
    b.put(
        "dut.sv",
        "module dut; stub u(.q()); endmodule module stub(input q); endmodule",
    );
    reject(
        &b,
        &pins(3, r#""acmi":[{"port":"u.q","node":"q"}]"#),
        SV,
        "unconnected analog port q",
    );
}

const STRUCTURE: &str = r#"{"settings":{"r_on":50,"r_off":2000},"ports":{
    "a2d":[{"port":"sense","nodes":["a","vdd"]},{"port":"again","node":"a"}],
    "d2a":[{"port":"z","node":"z"},{"port":"data","nodes":["q","r"],"rz":"inf"}]}}"#;

fn fixture() -> Bench {
    let b = Bench::new();
    b.put(
        "d.sp",
        "Packed boundary
Vdd vdd 0 1
V1 a 0 PWL(0 0 4p 0 5p 1 11p 1 12p 0)
R1 q 0 1k
R2 r 0 1k
R3 z 0 1k
.tran 1p 20p
.end
",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module dut(input [5:4] sense, input again, output [0:1] data, output z);
assign data = {sense[5], sense[4]};
assign z = ~again;
endmodule
",
    );
    b
}

#[test]
fn v3_and_v4_preserve_the_release_report_and_shared_node_order() {
    let b = fixture();
    let report = |version| {
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":{version},"structure":{STRUCTURE}}}"#),
        );
        b.run(&[REPORT, SV].concat(), 0).stdout
    };
    let bytes = report(3);
    assert_eq!(bytes, report(4));
    assert_eq!(
        hex(&sha256_bytes(&crate::wave_a::ie_bytes(&bytes))),
        "6be81ce96a7bbe6bf1f28924a34e769a0834d0093fa4ca6c11ac6eee103038db"
    );
    // Reorder the DUT formals and add v4 measurements. Neither changes
    // the boundary rows, which are in map order within each direction.
    b.put(
        "dut.sv",
        "module dut(output z, output [0:1] data, input again, input [5:4] sense); endmodule",
    );
    let structure = STRUCTURE.replacen('{', r#"{"snapshots":[{"t":0,"probes":["a"]}],"#, 1);
    b.put(
        "map.json",
        &format!(
            r#"{{"power_domains":[{{"rail":"vdd"}}],"structure":{structure},"schema_version":4}}"#
        ),
    );
    assert_eq!(bytes, b.run(&[REPORT, SV].concat(), 0).stdout);
    let doc = json::parse(std::str::from_utf8(&bytes).unwrap());
    let rows = doc["summary"]["boundaries"].array();
    let bindings: Vec<_> = rows
        .iter()
        .map(|r| (r["port"].string(), r["node"].string()))
        .collect();
    assert_eq!(
        bindings,
        [
            ("z", "z"),
            ("data[1]", "q"),
            ("data[0]", "r"),
            ("sense[4]", "a"),
            ("sense[5]", "vdd"),
            ("again", "a")
        ]
    );
    // Without a DUT there are no declared bounds. Keep the complete
    // zero-based IE report emitted by the 405dff43 release.
    let map_only = b.run(&[REPORT, &["--top", "dut"]].concat(), 0);
    assert_eq!(
        hex(&sha256_bytes(&crate::wave_a::ie_bytes(&map_only.stdout))),
        "d92271c61f242aa8b43ea78e36e031593570dd8af6a5b232770f7819d643042f"
    );
}

#[test]
fn deckless_ie_report_without_listed_ports_2111() {
    let b = fixture();
    b.put("dut.sv", "module dut(input a, output q); endmodule");
    // Without --netlist, auto_connect still needs a source of analog nodes.
    reject(
        &b,
        r#"{"schema_version":3,"structure":{"auto_connect":true}}"#,
        SV,
        "missing --netlist or connect map islands",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"auto_connect":true,"islands":{"core":"d.sp"}}}"#,
    );
    let report = || String::from_utf8(b.run(&[REPORT, SV].concat(), 0).stdout).unwrap();
    let text = report();
    let doc = json::parse(&text);
    assert_eq!(doc["summary"]["connect_summary"]["explicit"].number(), 0.);
    assert_eq!(
        doc["summary"]["connect_summary"]["auto_connected"].number(),
        2.
    );
    let rows = doc["summary"]["boundaries"].array();
    assert_eq!(rows.len(), 2);
    for (row, port) in rows.iter().zip(["q", "a"]) {
        assert_eq!(row["port"].string(), port);
        assert_eq!(row["node"].string(), port);
        assert_eq!(row["connection"].string(), "auto");
    }

    // A capture-only map has no electrical crossings or need for a deck.
    b.put(
        "dut.sv",
        "module dut(input a, output code, ready); endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"bindings":{"open":["a"]},"captures":{"adc":{"code":"code","strobe":"ready"}}}}"#,
    );
    assert!(json::parse(&report())["summary"]["boundaries"]
        .array()
        .is_empty());
}

#[test]
fn ie_report_uses_preprocessed_packed_bounds_with_a_deck_2111() {
    if !installed("iverilog") {
        return;
    }
    let b = fixture();
    b.put(
        "map.json",
        &format!(r#"{{"schema_version":3,"structure":{STRUCTURE}}}"#),
    );
    b.put(
        "dut.sv",
        "module dut(input [`MSB:4] sense, input again, output [0:1] data, output z); endmodule",
    );
    let args = [
        "cosim",
        "d.sp",
        "--connect",
        "map.json",
        "-D",
        "MSB=5",
        "--ie-report",
    ];
    let out = b.run(&[&args[..], SV].concat(), 0);
    let table = String::from_utf8(out.stdout).unwrap();
    for (port, node) in [
        ("data[1]", "q"),
        ("data[0]", "r"),
        ("sense[4]", "a"),
        ("sense[5]", "vdd"),
    ] {
        assert!(
            table.contains(&format!("port={port} node=\"{node}\"")),
            "{table}"
        );
    }
}

#[test]
fn recorded_vectors_and_stdout_are_byte_identical_at_one_and_four_threads() {
    if !installed("iverilog") || !installed("vvp") {
        return;
    }
    let b = fixture();
    let trial = |version, threads| {
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":{version},"structure":{STRUCTURE}}}"#),
        );
        let out = b.run(
            &[
                &["cosim", "d.sp", "--connect", "map.json"],
                SV,
                &[
                    "--threads",
                    threads,
                    "--probe",
                    "d(data[1]),d(data[0]),d(sense[4]),d(sense[5]),d(z)",
                ],
            ]
            .concat(),
            0,
        );
        (
            out.stdout,
            out.stderr,
            b.read("cosim.events"),
            b.read("cosim.zwf"),
        )
    };
    let baseline = trial(3, "1");
    let events = std::str::from_utf8(&baseline.2).unwrap();
    let first: Vec<_> = events
        .lines()
        .take(6)
        .map(|row| row.split('\t').nth(2).unwrap())
        .collect();
    assert_eq!(
        first,
        ["sense[4]", "sense[5]", "again", "z", "data[1]", "data[0]"]
    );
    assert!(events.contains("\td2a\tdata[1]\t1") && !baseline.3.is_empty());
    for (version, threads) in [(3, "4"), (4, "1"), (4, "4")] {
        assert_eq!(baseline, trial(version, threads));
    }
}
