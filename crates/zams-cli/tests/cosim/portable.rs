use super::{column, Bench};

#[test]
fn verilator_primes_real_inputs_before_checking_pad_resolution() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "pad divider\nVdd vdd 0 1\nRp pad vdd 1k\nVx x 0 0.6\n.tran 1p 100p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
            "io_udn":[{"port":"pad","node":"pad"}],
            "a2d_real":[{"port":"xi","node":"x"}]}}}"#,
    );
    for (net, drive) in [
        ("norton_net", "norton_thv(1, xi, 1000.0)"),
        ("EEnet", "ee_abs(1, xi, 1000.0, 0.0)"),
    ] {
        b.put(
            "dut.sv",
            &format!(
                "`timescale 1ps/1fs\nimport zams_norton_pkg::*;\n\
                 module sar(inout {net} pad, input real xi);\n\
                 assign pad = {drive};\nendmodule\n"
            ),
        );
        for (backend, bin) in super::sv_compilers() {
            let run = |threads| {
                b.recording(
                    "dut.sp",
                    "sar",
                    threads,
                    &super::native(backend, &bin, &["--threads", threads]),
                );
                let mut wave = b.wave(&format!("{threads}.zwf"));
                let v = column(&mut wave, "v(pad)");
                assert!(
                    (v.last().unwrap() - 0.8).abs() < 1e-12,
                    "{backend} {net}: {v:?}"
                );
                v.into_iter().map(f64::to_bits).collect::<Vec<_>>()
            };
            assert_eq!(run("1"), run("4"));
        }
    }
}

#[test]
fn icarus_parses_unused_norton_drivers_in_the_top_and_library_files() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "divider\nVdd vdd 0 1\nVen en 0 1\nRp pad 0 100\n.tran 10p 1n\n.end\n",
    );
    b.put("map.json", r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"en","node":"en"}],"io_udn":[{"port":"pad","node":"pad"}]}}}"#);
    let head = "`timescale 1ps/1fs\nimport zams_norton_pkg::*;\n";
    let top = "module sar(input logic en, inout norton_net pad);
               assign pad = norton_thv(en, 1.0, 100.0); endmodule\n";
    let other = "module unused(input logic en, inout norton_net pad);
                 assign pad = norton_thv(en, 0.5, 50.0); endmodule\n";
    let ee = other.replace("norton_net", "zams_norton_pkg::EEnet");
    b.put("lib.sv", other);
    b.put("sources.f", "lib.sv\n");
    for (src, extra) in [
        (format!("{head}{top}{other}"), &[][..]),
        (format!("{head}{ee}{top}"), &[][..]),
        (format!("{head}{top}"), &["-f", "sources.f"][..]),
    ] {
        b.put("dut.sv", &src);
        let flags = [
            "--digital-backend",
            "icarus",
            "--no-wave",
            "--probe",
            "v(pad)",
        ];
        let text = super::success(b.cosim("dut.sp", &[&flags[..], extra].concat()));
        assert!(text.contains("v(pad) = 5.00000000000000000e-1"), "{text}");
        assert_eq!(b.bytes("dut.sv"), src.as_bytes());
        assert_eq!(b.bytes("lib.sv"), other.as_bytes());
    }
}

#[test]
fn raw_wire_separates_release_from_analog_readback() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "pad\nVdd vdd 0 1\nRpull vdd pad 1k\n.tran 1p 12p\n.end\n",
    );
    let dut = r#"`timescale 1ps/1fs
module sar(inout wire pad);
    reg en = 0;
    assign pad = en ? 1'b0 : 1'bz;
    initial begin #4 en = 1; #4 en = 0; end
    always @(pad) $display("sense %b", pad);
endmodule"#;
    b.put("dut.sv", dut);
    for key in ["io", "inout", "acmi"] {
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":3,"structure":{{"ports":{{"{key}":[{{"port":"pad","node":"pad","rlo":5,"tr_ps":0}}]}}}}}}"#),
        );
        let stdout = b.recording("dut.sp", "sar", key, &["--wave-grid", "uniform"]);
        assert!(
            stdout
                .replace("\r\n", "\n")
                .contains("sense 1\nsense 0\nsense 1"),
            "{stdout}"
        );
        let mut wave = b.wave(&format!("{key}.zwf"));
        let v = column(&mut wave, "v(pad)");
        assert!(v[2] > 0.99 && v[6] < 0.01 && v[10] > 0.99, "{v:?}");
        assert_eq!(b.bytes("dut.sv"), dut.as_bytes());
    }

    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"io":[{"out":"pad__out","oe":"pad__oe","in":"pad","node":"pad","rlo":5,"tr_ps":0}]}}}"#,
    );
    b.put(
        "dut.sv",
        &dut.replace(
            "inout wire pad",
            "input wire pad, output wire pad__out, pad__oe",
        )
        .replace("assign pad =", "assign pad__oe = en; assign pad__out ="),
    );
    b.recording("dut.sp", "sar", "split", &["--wave-grid", "uniform"]);
    for ext in ["events", "zwf"] {
        for key in ["io", "inout", "acmi"] {
            assert!(
                b.bytes(&format!("{key}.{ext}")) == b.bytes(&format!("split.{ext}")),
                "{key}.{ext}"
            );
        }
    }
}

#[test]
fn nested_generate_drivers_resolve_per_array_element() {
    let b = Bench::new();
    b.put("dut.sp", "pads\nRp p 0 1k\nRq q 0 1k\n.tran 1p 12p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"portable_udn":true,"ports":{"io_udn":[{"port":"pad","nodes":["p","q"]}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar(inout norton_net pad[0:1]);
    for (genvar i=0; i<2; i++)
        for (genvar j=0; j<2; j++)
            assign pad[i] = norton_thv(1, 1.2, 600.0);
endmodule"#,
    );
    for (backend, bin) in super::sv_compilers() {
        b.recording("dut.sp", "sar", backend, &super::native(backend, &bin, &[]));
        let mut wave = b.wave(&format!("{backend}.zwf"));
        for i in 0..2 {
            let g = column(&mut wave, &format!("r(pad[{i}]__g)"));
            let resistance = 1.0 / g.last().unwrap();
            assert!(
                (resistance - 300.0).abs() < 1e-10,
                "{backend} pad[{i}]: {resistance}"
            );
        }
    }
}

#[test]
fn generated_eenet_rejects_repeated_capacitance_before_simulation() {
    let b = Bench::new();
    b.put("dut.sp", "pads\nRp p 0 1k\nRq q 0 1k\n.tran 1p 12p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"portable_udn":true,"ports":{"io_udn":[{"port":"pad","nodes":["p","q"]}]}}}"#,
    );
    let src = r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar(inout EEnet pad[0:1]);
    for (genvar i=0; i<2; i++)
        for (genvar j=0; j<2; j++)
            assign pad[i] = ee_abs(1, 1.0, 100.0, 1e-12);
endmodule"#;
    b.put("dut.sv", src);
    let flags = ["--digital-backend", "icarus", "--no-wave"];
    let out = b.cosim("dut.sp", &flags);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("COSIM-EE-CAP") && err.contains("generate loop"),
        "{err}"
    );
    super::expect_code(out, 3);

    for supported in [
        src.replace("1e-12", "0.0"),
        src.replace("for (genvar j=0; j<2; j++)", ""),
    ] {
        b.put("dut.sv", &supported);
        super::success(b.cosim("dut.sp", &flags));
    }
}

#[test]
fn generated_eenet_accepts_a_local_enable_per_lane() {
    let b = Bench::new();
    b.put("dut.sp", "pads\nRp p 0 1k\nRq q 0 1k\n.tran 1p 12p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"portable_udn":true,"ports":{"io_udn":[{"port":"pad","nodes":["p","q"]}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar(inout EEnet pad[0:1]);
    for (genvar i=0; i<2; i++) begin : lane
        wire en = 1'b1;
        assign pad[i] = ee_abs(en, 1.0, 100.0, 1e-12);
    end
endmodule"#,
    );
    let out = b.cosim("dut.sp", &["--digital-backend", "icarus", "--no-wave"]);
    super::expect_code(out, 0);
}

#[test]
fn shadowed_array_index_preserves_all_generate_drivers() {
    for (backend, bin) in super::sv_compilers() {
        check_shadowed_index("localparam int i=0;", backend, &bin);
    }
}

#[test]
fn imported_array_index_preserves_all_generate_drivers() {
    // Xezim 0.12 binds i to the outer genvar even in unmodified SV.
    for declaration in ["import cfg::i;", "import cfg::*;"] {
        check_shadowed_index(declaration, "icarus", "iverilog");
    }
}

fn check_shadowed_index(declaration: &str, backend: &str, bin: &str) {
    let b = Bench::new();
    b.put("dut.sp", "pads\nRp p 0 1k\nRq q 0 1k\n.tran 1p 12p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"portable_udn":true,"ports":{"io_udn":[{"port":"pad","nodes":["p","q"]}]}}}"#,
    );
    b.put(
        "dut.sv",
        &format!(
            r#"`timescale 1ps/1fs
package cfg; localparam int i = 0; endpackage
import zams_norton_pkg::*;
module sar(inout norton_net pad[0:1]);
    for (genvar i=0; i<2; i++) begin : outer
        for (genvar j=0; j<2; j++) begin : inner
            {declaration}
            assign pad[i] = norton_thv(1, 1.2, 600.0);
        end
    end
endmodule"#
        ),
    );
    b.recording("dut.sp", "sar", backend, &super::native(backend, bin, &[]));
    let mut wave = b.wave(&format!("{backend}.zwf"));
    let g = column(&mut wave, "r(pad[0]__g)");
    let resistance = 1.0 / g.last().unwrap();
    assert!(
        (resistance - 150.0).abs() < 1e-10,
        "{backend} {declaration}: {resistance}"
    );
    assert_eq!(column(&mut wave, "r(pad[1]__g)").last(), Some(&0.0));
}

#[test]
fn portable_slot_headers_preserve_lexical_bindings_and_literals() {
    let b = Bench::new();
    b.put("dut.sp", "pad\nRp p 0 1k\n.tran 1p 12p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"portable_udn":true,"ports":{"io_udn":[{"port":"pad","node":"p"}]}}}"#,
    );
    for (loops, drivers) in [
        ("for (genvar i=0; i<N; i++) for (genvar N=0; N<2; N++)", 4),
        ("for (genvar i=0; i<2; i++) for (genvar j=0; j<=i; j++)", 3),
        (r"for (genvar i=0; i < \limit.x ; i++)", 2),
        ("import cfg::*; for (genvar i=0; i < 8'd2; i++)", 2),
        ("import cfg::*; for (genvar i=0; i < 8'sh02; i++)", 2),
        ("import cfg::*; for (genvar i=0; i < limits::N; i++)", 2),
    ] {
        b.put(
            "dut.sv",
            &format!(
                r#"`timescale 1ps/1fs
package cfg; localparam int M=1; endpackage
package limits; localparam int N=2; endpackage
import zams_norton_pkg::*;
module sar #(parameter N=2, parameter \limit.x =2)(inout norton_net pad);
    if (1) begin : bank
        {loops} assign pad = norton_thv(1, 1.2, 600.0);
    end
endmodule"#
            ),
        );
        b.recording("dut.sp", "sar", "slots", &["--digital-backend", "icarus"]);
        let g = column(&mut b.wave("slots.zwf"), "r(pad__g)");
        assert!(
            (g.last().unwrap() * 600.0 - f64::from(drivers)).abs() < 1e-10,
            "{loops}: {g:?}"
        );
    }
}

#[test]
fn imported_generate_bound_fails_closed() {
    let b = Bench::new();
    b.put("dut.sp", "pad\nRp p 0 1k\n.tran 1p 12p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"portable_udn":true,"ports":{"io_udn":[{"port":"pad","node":"p"}]}}}"#,
    );
    for import in ["cfg::*", "cfg::N"] {
        b.put(
            "dut.sv",
            &format!(
                r#"`timescale 1ps/1fs
package cfg; localparam int N = 2; endpackage
import zams_norton_pkg::*;
module sar #(parameter N=1)(inout norton_net pad);
    if (1) begin : bank
        import {import};
        for (genvar i=0; i<N; i++)
            assign pad = norton_thv(1, 1.2, 600.0);
    end
endmodule"#
            ),
        );
        let out = b.cosim("dut.sp", &["--digital-backend", "icarus", "--no-wave"]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains("COSIM-UDN-DRIVER: scoped import N "), "{err}");
        super::expect_code(out, 3);
    }
}

#[test]
fn portable_slot_rejects_system_queries_before_elaboration() {
    let b = Bench::new();
    b.put("dut.sp", "pad\nRp p 0 1k\n.tran 1p 12p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"portable_udn":true,"ports":{"io_udn":[{"port":"pad","node":"p"}]}}}"#,
    );
    for (step, reason) in [
        ("j=j+($bits(W)!=32)", "scoped declaration W"),
        ("j=j+$clog2(2)", "system function $clog2"),
    ] {
        b.put(
            "dut.sv",
            &format!(
                r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar #(parameter int W=0)(inout norton_net pad);
    if (1) begin : bank
        wire [1:0] W;
        for (genvar j=0; j<2; {step})
            assign pad = norton_thv(1, 1.2, 600.0);
    end
endmodule"#
            ),
        );
        // Replaying $bits(W) at module scope would give a zero step.
        let out = b.cosim(
            "dut.sp",
            &[
                "--digital-backend",
                "icarus",
                "--digital-bin",
                "./missing-compiler",
            ],
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            err.contains(&format!("COSIM-UDN-DRIVER: {reason}")),
            "{err}"
        );
        super::expect_code(out, 3);
    }
}

#[test]
fn portable_array_matches_native_norton_words_and_restart() {
    use zams_solve::{NortonDriver, NortonNet};
    let b = Bench::new();
    b.put("dut.sp", "pads\nRp p 0 4\nRq q 0 1\n.tran 1p 12p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","nodes":["p","q"]}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar #(parameter N=2)(inout norton_net pad[0:N-1]);
    reg en = 1;
    assign pad[0] = norton_thv(en, 1.0, 4.0);
    assign pad[1] = norton_isrc(1, 1e16);
    assign pad[1] = zams_norton_pkg::norton_isrc(en, 1e-12);
    assign pad[1] = norton_isrc(1, -1e16);
    assign pad[1] = norton_thv(0, 0.0, -1.0);
    initial begin
        #3 $display("read %g %g %g", pad[0].V, pad[0].G, pad[1].J);
        #4 en <= 0;
    end
endmodule"#,
    );
    let reference = NortonNet::resolve(&[
        NortonDriver::Host(0.5),
        NortonDriver::Current(-1e16),
        NortonDriver::Current(1e16),
        NortonDriver::Current(1e-12),
    ])
    .unwrap();
    for mode in ["sampled", "event"] {
        let stdout = b.recording(
            "dut.sp",
            "sar",
            mode,
            &["--mode", mode, "--wave-grid", "uniform"],
        );
        assert!(stdout.contains("read 0.5 0.25 1e-12"), "{stdout}");
        let mut wave = b.wave(&format!("{mode}.zwf"));
        for (port, expected) in [
            ("pad[0]__g", 0.25),
            ("pad[0]__j", 0.25),
            ("pad[1]__g", reference.g),
            ("pad[1]__j", reference.j),
        ] {
            let words = column(&mut wave, &format!("r({port})"));
            assert_eq!(words[3].to_bits(), expected.to_bits());
            assert_eq!(words[9], 0.0);
        }
    }
    b.recording(
        "dut.sp",
        "sar",
        "save",
        &[
            "--wave-grid",
            "uniform",
            "--save-at",
            "4ps",
            "--save-state",
            "pads.ckpt",
        ],
    );
    b.recording(
        "dut.sp",
        "sar",
        "resume",
        &["--wave-grid", "uniform", "--restart", "pads.ckpt"],
    );
    for ext in ["events", "zwf"] {
        assert!(
            b.bytes(&format!("event.{ext}")) == b.bytes(&format!("resume.{ext}")),
            "{ext}"
        );
    }
}

#[test]
fn portable_invalid_active_drivers_cannot_publish() {
    let b = Bench::new();
    b.put("dut.sp", "pad\nRp p 0 4\n.tran 1p 12p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"acmi":[{"port":"pad","node":"p"}]}}}"#,
    );
    for drive in [
        "norton_isrc(1'bx,1.0)",
        "norton_thv(1,1.0,0.0)",
        "norton_host(0.0)",
    ] {
        b.put(
            "dut.sv",
            &format!(
                "import zams_norton_pkg::*;\nmodule sar(inout interconnect pad); assign pad = {drive}; endmodule"
            ),
        );
        let out = b.cosim("dut.sp", &[]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("COSIM-UDN-DRIVER: pad"),
            "{drive}: {err}"
        );
        assert!(!b.0.join("cosim.zwf").exists() && !b.0.join("cosim.events").exists());
    }
}

#[test]
fn inout_wire_drives_both_levels_and_tracks_external_edges_while_released() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "pad\nVdd vdd 0 1\nVext ext 0 PWL(0 0 5p 0 6p 1)\nRpull ext p 1k\n.tran 1p 12p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"io":[{"port":"pad","node":"p","rhi":5,"rlo":5,"tr_ps":0}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(inout wire pad);
    reg hi = 0, lo = 0;
    assign pad = hi ? 1'b1 : 1'bz;
    assign pad = lo ? 1'b0 : 1'bz;
    initial begin #2 hi = 1; #2 hi = 0; #4 lo = 1; #2 lo = 0; end
    always @(pad) $display("sense %b", pad);
endmodule"#,
    );
    for mode in ["event", "sampled"] {
        let stdout = b.recording(
            "dut.sp",
            "sar",
            mode,
            &["--mode", mode, "--wave-grid", "uniform"],
        );
        let reads: Vec<_> = stdout
            .lines()
            .filter_map(|line| line.strip_prefix("sense "))
            .collect();
        assert_eq!(reads, ["0", "1", "0", "1", "0", "1"], "{mode}: {stdout}");
        let mut wave = b.wave(&format!("{mode}.zwf"));
        let drive = column(&mut wave, "d(pad__out)");
        let enable = column(&mut wave, "d(pad__oe)");
        let sense = column(&mut wave, "d(pad)");
        let volts = column(&mut wave, "v(p)");
        // The external source rises while both assignments are Z (code 3).
        for (ps, out, oe, input) in [
            (1, 3., 0., 0.),
            (3, 1., 1., 1.),
            (5, 3., 0., 0.),
            (7, 3., 0., 1.),
            (9, 0., 1., 0.),
            (11, 3., 0., 1.),
        ] {
            assert_eq!(
                (drive[ps], enable[ps], sense[ps]),
                (out, oe, input),
                "{mode} at {ps} ps"
            );
            assert!((volts[ps] - input).abs() < 0.01, "{mode}: {volts:?}");
        }
    }
}

#[test]
fn portable_scalar_eenet_matches_packed_io_real_through_partial_and_full_release() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "bias\nVref ref 0 1\nRbias ref p 4\n.tran 1p 9p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"p"}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar(inout norton_net pad);
    reg src = 1, sink = 1;
    assign pad = norton_thv(src, 2.0, 4.0);
    assign pad = norton_isrc(sink, -0.125);
    initial begin
        #2 $display("both %g %g %g", pad.V, pad.G, pad.J);
        #1 src = 0;
        #2 $display("sink %g %g %g", pad.V, pad.G, pad.J);
        #1 sink = 0;
        #2 $display("off %g %g %g", pad.V, pad.G, pad.J);
    end
endmodule"#,
    );
    let stdout = b.recording("dut.sp", "sar", "portable", &["--wave-grid", "uniform"]);
    // The 4 ohm bias contributes to V = (0.25 + J) / (0.25 + G),
    // but never to the DUT's G and J.
    for reading in ["both 1.25 0.25 0.375", "sink 0.5 0 -0.125", "off 1 0 0"] {
        assert!(stdout.lines().any(|line| line == reading), "{stdout}");
    }
    let mut wave = b.wave("portable.zwf");
    let voltage = [1.25, 1.25, 1.25, 0.5, 0.5, 0.5, 1., 1., 1., 1.];
    assert_eq!(column(&mut wave, "v(p)"), voltage);
    assert_eq!(column(&mut wave, "r(pad)"), voltage);

    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"io_real":[{"sense_port":"pad","node":"p","g_port":"pad__g","j_port":"pad__j"}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(input [63:0] pad, output [63:0] pad__g, pad__j);
    real g = 0.25, j = 0.375;
    initial begin #3 g = 0.0; j = -0.125; #3 j = 0.0; end
    assign pad__g = $realtobits(g);
    assign pad__j = $realtobits(j);
endmodule"#,
    );
    b.recording("dut.sp", "sar", "packed", &["--wave-grid", "uniform"]);
    for ext in ["events", "zwf"] {
        assert_eq!(
            b.bytes(&format!("portable.{ext}")),
            b.bytes(&format!("packed.{ext}")),
            "{ext}"
        );
    }
}
