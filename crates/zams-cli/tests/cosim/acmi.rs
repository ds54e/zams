use super::{column, success, xezim, Bench};

const DECK: &str = "Mixed interfaces
Vdd dd 0 1
Vin analog_in 0 1.0000000000000002
R0 bit0 0 1k
R1 bit1 0 1k
Rpad pad dd 1k
.subckt load p
Rload p 0 10
.ends
Xcore analog_out load
Ree ee 0 4
.tran 1p 8p
.end
";
const DUT: &str = r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar(input real unused, sample, output real drive,
           input wire rx, readback, output wire [1:0] data,
           output wire tx, output reg disable_n, inout norton_net ee);
    initial begin disable_n = 0; #4 disable_n = 1; end
    assign data = {rx, disable_n};
    assign tx = 0;
    assign ee = norton_thv(1, 1.0, 4.0);
    always @* drive = disable_n ? -sample : sample;
endmodule
"#;

const MAP: &str = r#"{"schema_version":3,"structure":{
  "bindings":{"open":["unused"]},
  "instance":"top.Xcore.u",
  "domains":{"top.Xcore":{"vdd":"dd","vss":"0"}},"ports":{
  "acmi":[
    {"port":"ee","node":"ee"},
    {"port":"sample","node":"analog_in"},
    {"out":"tx","oe":"disable_n","in":"readback","node":"pad",
     "drive":"open_drain","oe_polarity":"low","x_enable":"release","rlo":5},
    {"port":"drive","node":"analog_out"},
    {"port":"rx","node":"dd"},
    {"port":"data","nodes":["bit0","bit1"]}
  ]
}}}"#;

#[test]
fn mixed_acmi_matches_across_backends_and_worker_counts() {
    let b = Bench::new();
    b.put("dut.sp", DECK);
    b.put("dut.sv", DUT);
    b.put("map.json", MAP);
    b.put(
        "views.json",
        r#"{"ie_cards":{"top.Xcore":{"vsup":"auto","rhi":10},"*":{"vsup":1.8,"rhi":80}}}"#,
    );
    let mut baseline = None;
    let mut backends = vec![("icarus", std::path::PathBuf::from("iverilog"))];
    if let Some(bin) = xezim::binary() {
        backends.push(("xezim", bin));
    }
    for (backend, bin) in backends {
        let opts = [
            "--digital-backend",
            backend,
            "--digital-bin",
            bin.to_str().unwrap(),
            "--config",
            "views.json",
        ];
        let report = success(b.cosim("dut.sp", &[&opts[..], &["--ie-report", "--json"]].concat()));
        assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.zwf").exists());
        let kinds: Vec<_> = report
            .split("\"kind\":\"")
            .skip(1)
            .map(|s| s.split('"').next().unwrap())
            .collect();
        assert_eq!(kinds, ["L2E", "L2E", "E2L", "Bidir", "R2E", "E2R", "N2E"]);
        assert!(report.contains(r#""r_ohm":10"#), "{report}");
        assert!(report.contains(r#""oe_polarity":"low""#), "{report}");
        for workers in ["1", "20"] {
            let id = format!("{backend}-{workers}");
            b.recording(
                "dut.sp",
                "sar",
                &id,
                &[&opts[..], &["--threads", workers, "--wave-grid", "uniform"]].concat(),
            );
            let mut wave = b.wave(&format!("{id}.zwf"));
            assert_eq!(
                column(&mut wave, "r(drive)")[2].to_bits(),
                0x3ff0000000000001
            );
            assert_eq!(
                column(&mut wave, "r(drive)")[6].to_bits(),
                0xbff0000000000001
            );
            assert!((column(&mut wave, "v(analog_out)")[6] + 0.5).abs() < 1e-9);
            assert!((column(&mut wave, "v(ee)")[2] - 0.5).abs() < 1e-9);
            assert_eq!(column(&mut wave, "d(data[1])")[2], 1.);
            let pad = column(&mut wave, "v(pad)");
            assert!(pad[2] < 0.01 && pad[6] > 0.99, "{pad:?}");
            let result = (
                report.clone(),
                b.bytes(&format!("{id}.events")),
                b.bytes(&format!("{id}.zwf")),
            );
            let expected = baseline.get_or_insert_with(|| result.clone());
            assert_eq!(expected.0, result.0, "{id}");
            assert_eq!(expected.1, result.1, "{id}");
            assert!(expected.2 == result.2, "{id} wave differs");
        }
    }
    assert_eq!(b.bytes("dut.sp"), DECK.as_bytes());
    assert_eq!(b.bytes("dut.sv"), DUT.as_bytes());
}

#[test]
fn acmi_report_and_bus_follow_embedded_cards_and_local_supplies() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input logic [1:0] rx); endmodule");
    for (deck, rail, volts) in [("root.scs", "vcore", 1), ("io.scs", "vio", 3)] {
        b.put(
            deck,
            &format!(
                "simulator lang=spectre
subckt leaf (p)
R1 (p 0) resistor r=1k
ends
subckt block (p)
u (p) leaf
ends
cluster (sig) block
Vdd ({rail} 0) vsource dc={volts}
Vin (sig 0) vsource dc=0.75
amsd {{ ie scope=top.cluster vsup=auto rhi=64 }}
run tran stop=6p"
            ),
        );
    }
    b.put(
        "cfg.json",
        r#"{"ie_cards":{"*":{"vsup":1.8,"rlo":75},"top.cluster.u":{"tr_ps":3}}}"#,
    );
    // Neither domain is named after the island. Resolve unqualified rail
    // names using the deck that owns each bit, including the unnamed root.
    let map = r#"{"schema_version":3,"structure":{"islands":{"aux":"io.scs"},
      "domains":{"core":{"vdd":"vcore","vss":"0"},"io":{"vdd":"vio","vss":"0"}},"ports":{
      "acmi":[{"port":"rx","nodes":["aux.sig","sig"],"instance":"top.cluster.u.pad"}]}}}"#;
    b.put("map.json", map);
    let report = || success(b.cosim("root.scs", &["--config", "cfg.json", "--ie-report"]));
    let first = report();
    let rows: Vec<_> = first.lines().collect();
    assert_eq!(rows.len(), 3);
    for (bit, dd) in ["vio", "vcore"].iter().enumerate() {
        let row = rows[bit + 1];
        assert!(row.contains(&format!("port=rx[{bit}]")), "{row}");
        assert!(
            row.contains(&format!("vdd=\"{dd}\" vss=\"0\" vsup=auto rhi=64 rlo=75")),
            "{row}"
        );
        assert!(row.contains("trise_s=3e-12 tfall_s=3e-12"), "{row}");
    }
    b.put(
        "map.json",
        &map.replace(
            r#""core":{"vdd":"vcore","vss":"0"},"io":{"vdd":"vio","vss":"0"}"#,
            r#""io":{"vss":"0","vdd":"vio"},"core":{"vss":"0","vdd":"vcore"}"#,
        ),
    );
    assert_eq!(report(), first);
    b.recording("root.scs", "sar", "bus", &["--config", "cfg.json"]);
    let mut wave = b.wave("bus.zwf");
    assert_eq!(column(&mut wave, "d(rx[0])")[0], 0.);
    assert_eq!(column(&mut wave, "d(rx[1])")[0], 1.);
}

#[test]
fn acmi_rejects_bad_shapes_before_printing_a_partial_report() {
    let b = Bench::new();
    for (decl, pin) in [
        ("input wire p", r#""port":"p","nodes":["a","b"]"#),
        ("output real p[0:1]", r#""port":"p","node":"a""#),
        ("inout norton_net p[0:0]", r#""port":"p","node":"a""#),
        ("inout norton_net p", r#""port":"p","nodes":["a"]"#),
        ("inout norton_net p[1:0]", r#""port":"p","nodes":["a","b"]"#),
        (
            "input real p",
            r#""port":"p","node":"a","drive":"open_drain""#,
        ),
        (
            "output reg p",
            r#""port":"p","node":"a","oe_polarity":"low""#,
        ),
        (
            "output reg p, en, input real i",
            r#""out":"p","oe":"en","in":"i","node":"a""#,
        ),
    ] {
        b.put(
            "dut.sv",
            &format!("module sar(input logic valid, {decl}); endmodule"),
        );
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":3,"structure":{{"ports":{{"acmi":[{{"port":"valid","node":"c"}},{{{pin}}}]}}}}}}"#),
        );
        let out = b.run(&[
            "cosim",
            "--ie-report",
            "--connect",
            "map.json",
            "--sv",
            "dut.sv",
            "--top",
            "sar",
            "--json",
        ]);
        assert!(
            !out.status.success()
                && super::json::parse(std::str::from_utf8(&out.stdout).unwrap())["runs"]
                    .array()
                    .is_empty(),
            "{decl} {out:?}"
        );
    }
}

#[test]
fn acmi_report_is_independent_of_object_order_and_keeps_pad_and_real_settings() {
    let b = Bench::new();
    let mut fields = [
        r#""inout":[{"port":"wire_pad","node":"w","pull_down_ohm":250}]"#,
        r#""io":[{"out":"o","oe":"en","in":"i","node":"p","drive":"open_drain","c_pad_f":1e-12}]"#,
        r#""d2a_real":[{"node":"b","g_port":"g","j_port":"j","dc_g":0.5,"dc_j":1,"tr_ps":4}]"#,
        r#""io_udn":[{"port":"ee","nodes":["p0","p1"],"return":"ret","ref_node":"ref","levels":[0.25,0.5],"direction":"rise","delta_abs":0.01,"slope":2}]"#,
    ];
    for format in ["table", "json"] {
        let report = |fields: &[&str]| {
            b.put(
                "map.json",
                &format!(
                    r#"{{"schema_version":3,"structure":{{"ports":{{{}}}}}}}"#,
                    fields.join(",")
                ),
            );
            success(
                b.run(
                    &[
                        &["cosim", "--ie-report", "--connect", "map.json"][..],
                        super::ie_report::report_flags(format),
                    ]
                    .concat(),
                ),
            )
        };
        let first = report(&fields);
        fields.reverse();
        assert_eq!(report(&fields), first);
        for field in [
            "open_drain",
            "c_pad_f",
            "pull_down_ohm",
            "g_port",
            "j_port",
            "dc_g",
            "dc_j",
            "tr_s",
            "levels",
            "rise",
            "delta_abs",
            "slope",
            "return",
            "ref_node",
        ] {
            assert!(first.contains(field), "missing {field} in {first}");
        }
        assert!(first.find("ee[0]").unwrap() < first.find("ee[1]").unwrap());
    }
}

#[test]
fn acmi_eenet_array_uses_independent_island_stamps() {
    let b = Bench::new();
    for (file, rhi) in [("a.scs", 10), ("b.scs", 80)] {
        b.put(
            file,
            &format!(
                "simulator lang=spectre
Rload (p 0) resistor r=4
amsd {{ ie rhi={rhi} }}
run tran stop=5p"
            ),
        );
    }
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"islands":{"aux":"b.scs"},"ports":{
      "acmi":[{"port":"pad","nodes":["aux.p","p"]}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"import zams_norton_pkg::*;
module sar #(parameter N=2)(inout norton_net pad[0:N-1]);
    assign pad[0] = norton_thv(1, 1.0, 4.0);
    assign pad[1] = norton_thv(1, 2.0, 4.0);
endmodule"#,
    );
    b.recording("a.scs", "sar", "icarus", &["--digital-backend", "icarus"]);
    let mut wave = b.wave("icarus.zwf");
    assert!((column(&mut wave, "v(aux.p)")[0] - 0.5).abs() < 1e-9);
    assert!((column(&mut wave, "v(p)")[0] - 1.).abs() < 1e-9);
    if let Some(bin) = xezim::binary() {
        b.recording(
            "a.scs",
            "sar",
            "xezim",
            &[
                "--digital-backend",
                "xezim",
                "--digital-bin",
                bin.to_str().unwrap(),
            ],
        );
        for ext in ["zwf", "events"] {
            assert!(
                b.bytes(&format!("icarus.{ext}")) == b.bytes(&format!("xezim.{ext}")),
                "{ext}"
            );
        }
    }
}
