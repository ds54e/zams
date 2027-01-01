#[path = "../cosim/retired.rs"]
mod retired;
#[path = "../support/wave_a.rs"]
mod wave_a;
use wave_a::*;

fn matrix(backend: &str, variable: &str, default: &str) {
    let program = std::env::var(variable).ok();
    if program.is_none() && !installed(default) {
        return;
    }
    let binary = program.as_deref().unwrap_or(default);
    let b = Bench::new();
    let map = extended(&format!(r#"{OBS},{CHECK},"report":{{"report_only":true}}"#));
    let mut reference = None;
    for n in ["1", "2", "4", "8", "12"] {
        let args = ["--threads", n, "--digital-bin", binary];
        let baseline = b.cosim(MAP, backend, &args, 0);
        let original = (b.read("cosim.zwf"), b.read("cosim.events"));
        assert_eq!(&original, reference.get_or_insert_with(|| original.clone()));
        let observed = b.cosim(
            &map,
            backend,
            &[&args[..], &["--observe-out", "out.observe"]].concat(),
            0,
        );
        assert_eq!(original, (b.read("cosim.zwf"), b.read("cosim.events")));
        for key in [
            "committed_trajectory_hash",
            "event_log_hash",
            "structure_sha256",
        ] {
            assert_eq!(
                baseline["summary"][key].string(),
                observed["summary"][key].string()
            );
        }
        assert_eq!(
            observed["summary"]["observe_log_hash"].string(),
            "acafd02a1256068d"
        );
        assert_eq!(
            b.read("out.observe"),
            b"#zams.observe/1\n0\tstate\t0\n5000\tstate\t1\n12000\tstate\t0\n"
        );
    }
    b.cosim(
        &map.replace(r#""path":"state""#, r#""path":"missing""#),
        backend,
        &["--digital-bin", binary],
        3,
    );
}
#[test]
fn icarus_passive() {
    matrix("icarus", "IVERILOG", "iverilog")
}
#[test]
fn verilator_passive() {
    let b = Bench::new();
    for map in [MAP.to_owned(), extended(OBS)] {
        b.put("map.json", &map);
        let args = [
            "cosim",
            "d.sp",
            "dut.sv",
            "--top",
            "dut",
            "--connect",
            "map.json",
            "--digital-backend",
            "verilator",
            "--observe-out",
            "out.observe",
        ];
        retired::check(&b.run(&args, 3));
        for file in ["out.observe", "cosim.zwf", "cosim.events"] {
            assert!(!b.0.join(file).exists(), "{file}");
        }
    }
}
#[test]
fn celox_passive() {
    matrix("celox", "ZAMS_CELOX_RUNNER", "celox-cosim")
}
#[test]
fn veryl_passive() {
    matrix("celox-veryl", "ZAMS_CELOX_RUNNER", "celox-cosim");
    let binary = std::env::var("ZAMS_CELOX_RUNNER").unwrap_or_else(|_| "celox-cosim".into());
    if !installed(&binary) {
        return;
    }
    let b = Bench::new();
    for len in [1, 2] {
        b.put(
            "dut.veryl",
            &format!(
                "module dut (a: input logic, q: output logic,) {{
                var state: logic [{len}];
                assign state[0] = a;
                assign q = state[0];
            }}"
            ),
        );
        let r = b.cosim(
            &extended(OBS),
            "celox-veryl",
            &["--digital-bin", &binary],
            3,
        );
        assert!(r["diagnostics"].array()[0]["message"]
            .string()
            .contains("observe.rtl[0]: array"));
    }
    b.put(
        "dut.veryl",
        "module Leaf (a: input logic, q: output logic,) {
    let state: logic = a;
    assign q = state;
}
module dut (a: input logic, q: output logic,) {
    var bus: logic<2>;
    for i in 0..2 :g {
        inst u: Leaf (a, q: bus[i]);
    }
    assign q = bus[0] | bus[1];
}
",
    );
    let map = extended(&OBS.replace(r#""path":"state""#, r#""path":"u.state""#));
    let r = b.cosim(&map, "celox-veryl", &["--digital-bin", &binary], 3);
    assert!(r["diagnostics"].array()[0]["message"]
        .string()
        .contains("observe.rtl[0]: ambiguous"));
}
#[test]
fn xezim_passive() {
    matrix("xezim", "XEZIM_BIN", "xezim")
}
#[test]
fn late_observer_and_overflow_publish() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    let args = ["--observe-out", "out.observe"];
    b.put("dut.sv","`timescale 1fs/1fs\nmodule dut(input a,output q);assign q=a;reg state=0;initial #5001 state=1;endmodule\n");
    b.cosim(&extended(OBS), "icarus", &args, 0);
    assert_eq!(
        b.read("out.observe"),
        b"#zams.observe/1\n0\tstate\t0\n5001\tstate\t1\n"
    );
    b.put("dut.sv","`timescale 1fs/1fs\nmodule dut(input a,output q);assign q=a;reg state=0;initial repeat(65537) #1 state=~state;endmodule\n");
    b.put(
        "d.sp",
        "Overflow\nVdd vdd 0 1\nV1 a 0 PWL(0 0 80p 0 81p 1)\nR1 q 0 1k\n.tran 10p 90p\n.end\n",
    );
    for (map, code) in [(extended(OBS), 5), (extended(&format!("{OBS},{CHECK}")), 1)] {
        let r = b.cosim(&map, "icarus", &args, code);
        assert!(r["checks"]
            .array()
            .iter()
            .any(|c| c["status"].string() == "INCONCLUSIVE"));
        for file in ["out.observe", "cosim.zwf", "cosim.events"] {
            assert!(!b.read(file).is_empty());
        }
    }
}

#[test]
#[cfg(unix)]
fn one_fs_auto_cannot_fall_back_to_sv_for_observation() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    let args = ["--sync", "auto", "--tick", "1fs"];
    b.cosim(MAP, "icarus", &args, 0);
    let wave = b.read("cosim.zwf");
    let events = b.read("cosim.events");
    let r = b.cosim(&extended(OBS), "icarus", &args, 3);
    assert!(r["diagnostics"].array()[0]["message"]
        .string()
        .contains("1fs"));
    assert_eq!(b.read("cosim.zwf"), wave);
    assert_eq!(b.read("cosim.events"), events);
}

#[test]
fn celox_contiguous_unpacked_array_is_not_a_packed_word() {
    let binary = std::env::var("ZAMS_CELOX_RUNNER").unwrap_or_else(|_| "celox-cosim".into());
    if !installed(&binary) {
        return;
    }
    let b = Bench::new();
    b.put("dut.sv","module dut(input logic a,output logic q); logic [3:0] state[0:3]; assign state[0]={4{a}}; assign q=state[0][0]; endmodule\n");
    let r = b.cosim(&extended(OBS), "celox", &["--digital-bin", &binary], 3);
    assert!(
        r["diagnostics"].array()[0]["message"]
            .string()
            .contains("observe.rtl[0]: array"),
        "{r:?}"
    );
}

#[test]
fn veryl_instance_array_is_ambiguous() {
    let binary = std::env::var("ZAMS_CELOX_RUNNER").unwrap_or_else(|_| "celox-cosim".into());
    if !installed(&binary) {
        return;
    }
    let b = Bench::new();
    b.put(
        "dut.veryl",
        "module Leaf (a: input logic, q: output logic,) {
        let state: logic = a;
        assign q = state;
    }
    module dut (a: input logic, q: output logic,) {
        inst u: Leaf [2] (a, q);
    }",
    );
    let map = extended(&OBS.replace(r#""path":"state""#, r#""path":"u.state""#));
    let r = b.cosim(&map, "celox-veryl", &["--digital-bin", &binary], 3);
    assert!(
        r["diagnostics"].array()[0]["message"]
            .string()
            .contains("observe.rtl[0]: ambiguous"),
        "{r:?}"
    );
}

#[test]
fn xezim_rejects_non_signal_paths() {
    reject_non_signal_paths("xezim", "XEZIM_BIN", "xezim");
}

#[test]
fn verilator_rejects_non_signal_paths() {
    // Icarus now covers the pipe harness next to Xezim.
    reject_non_signal_paths("icarus", "IVERILOG", "iverilog");
}

fn reject_non_signal_paths(backend: &str, variable: &str, default: &str) {
    let binary = std::env::var(variable).unwrap_or_else(|_| default.into());
    if !installed(&binary) {
        return;
    }
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule Leaf; logic state; endmodule
    module dut(input wire a,output wire q);
        typedef logic [3:0] mem_t [0:3];
        typedef struct packed {logic valid;} status_t;
        Leaf u(); logic [3:0] m[0:3]; mem_t mem; status_t status;
        wire s = a; assign q=s;
    endmodule\n",
    );
    for path in ["m", "mem", "u", "s.foo", "status.foo", "u.missing"] {
        let map = extended(&OBS.replace(r#""path":"state""#, &format!(r#""path":"{path}""#)));
        let r = b.cosim(&map, backend, &["--digital-bin", &binary], 3);
        assert!(
            r["diagnostics"].array()[0]["message"]
                .string()
                .contains("observe.rtl[0]"),
            "{backend} {path}: {r:?}"
        );
    }
}

#[test]
fn real_observations_preserve_binary64() {
    for (backend, variable, default) in [
        ("xezim", "XEZIM_BIN", "xezim"),
        ("icarus", "IVERILOG", "iverilog"),
    ] {
        let binary = std::env::var(variable).unwrap_or_else(|_| default.into());
        if !installed(&binary) {
            continue;
        }
        let b = Bench::new();
        b.put(
            "dut.sv",
            "`timescale 1fs/1fs\nmodule Leaf;
            real state;
            initial begin state=1.2345678901234567; #3000 state=-0.125; end
        endmodule
        module dut(input wire a, output wire q); Leaf u(); assign q=a; endmodule\n",
        );
        let map = extended(&OBS.replace(r#""path":"state""#, r#""path":"u.state""#));
        b.cosim(
            &map,
            backend,
            &["--digital-bin", &binary, "--observe-out", "out.observe"],
            0,
        );
        let expected = format!(
            "#zams.observe/1\n0\tstate\tr{:016x}\n3000\tstate\tr{:016x}\n",
            1.2345678901234567_f64.to_bits(),
            (-0.125_f64).to_bits()
        );
        assert_eq!(
            String::from_utf8(b.read("out.observe")).unwrap(),
            expected,
            "{backend}"
        );
    }
}

#[test]
fn sv_observation_uses_the_declaring_scope() {
    for (backend, variable, default) in [
        ("xezim", "XEZIM_BIN", "xezim"),
        ("icarus", "IVERILOG", "iverilog"),
    ] {
        let binary = std::env::var(variable).unwrap_or_else(|_| default.into());
        if !installed(&binary) {
            continue;
        }
        let b = Bench::new();
        b.put(
            "dut.sv",
            "`timescale 1fs/1fs
typedef logic [3:0] flags_t;
package pk;
  typedef real volts;
  typedef flags_t nibble;
  typedef struct packed {nibble code;} status_t;
endpackage
module Leaf;
  pk::status_t s = 4'b1010;
endmodule
module dut(input wire a, output wire q);
  import pk::*;
  function automatic logic f;
    logic state;
    real flags;
    begin : g
      real item;
      item = 0;
      state = 0;
      f = state;
    end
  endfunction : f
  pk::volts state = 1.25;
  task automatic t;
    real flags;
    flags = 0;
  endtask : t
  flags_t flags = 4'bxxx1;
  typedef enum logic [1:0] {IDLE, RUN} mode_t;
  mode_t mode = RUN;
  generate
    nibble count = 4'd5;
    Leaf u();
  endgenerate
  typedef struct packed {logic valid; logic data;} pair_t;
  pair_t pair = 2'b10;
  generate if (1) begin : g
    logic item = 1;
  end endgenerate
  assign q = a;
endmodule
",
        );
        let map = extended(
            r#""observe":{"rtl":[
          {"name":"state","path":"state"}, {"name":"flags","path":"flags"},
          {"name":"mode","path":"mode"}, {"name":"count","path":"count"},
          {"name":"valid","path":"pair.valid"}, {"name":"item","path":"g.item"},
          {"name":"code","path":"u.s.code"}
        ]}"#,
        );
        b.cosim(MAP, backend, &["--digital-bin", &binary], 0);
        let baseline = (b.read("cosim.zwf"), b.read("cosim.events"));
        b.cosim(
            &map,
            backend,
            &["--digital-bin", &binary, "--observe-out", "out.observe"],
            0,
        );
        assert_eq!(baseline, (b.read("cosim.zwf"), b.read("cosim.events")));
        let expected = "#zams.observe/1\n\
             0\tstate\tr3ff4000000000000\n\
             0\tflags\txxx1\n\
             0\tmode\t01\n\
             0\tcount\t0101\n\
             0\tvalid\t1\n\
             0\titem\t1\n\
             0\tcode\t1010\n";
        assert_eq!(
            String::from_utf8(b.read("out.observe")).unwrap(),
            expected,
            "{backend}"
        );
    }
}

#[test]
fn sv_observation_respects_import_precedence_and_case_generate() {
    for (backend, variable, default) in [
        ("xezim", "XEZIM_BIN", "xezim"),
        ("icarus", "IVERILOG", "iverilog"),
    ] {
        let binary = std::env::var(variable).unwrap_or_else(|_| default.into());
        if !installed(&binary) {
            continue;
        }
        let b = Bench::new();
        b.put(
            "dut.sv",
            "`timescale 1fs/1fs
typedef logic [3:0] volts_t;
package pk;
  typedef real volts_t;
  typedef real flags_t;
  typedef enum logic [1:0] {IDLE, RUN} mode_t;
endpackage
module dut import pk::volts_t, pk::mode_t, pk::RUN; (input wire a, output wire q);
  typedef logic [3:0] flags_t;
  import pk::*;
  class C;
    logic state;
    real flags;
  endclass
  volts_t state = 1.25;
  flags_t flags = 4'bxxx1;
  generate case (1)
    1: begin : g mode_t mode = RUN; end
    default: begin : d logic unused; end
  endcase endgenerate
  assign q=a;
endmodule
",
        );
        let map = extended(
            r#""observe":{"rtl":[
              {"name":"state","path":"state"}, {"name":"flags","path":"flags"},
              {"name":"mode","path":"g.mode"}
            ]}"#,
        );
        b.cosim(
            &map,
            backend,
            &["--digital-bin", &binary, "--observe-out", "out.observe"],
            0,
        );
        let expected =
            "#zams.observe/1\n0\tstate\tr3ff4000000000000\n0\tflags\txxx1\n0\tmode\t01\n";
        assert_eq!(
            String::from_utf8(b.read("out.observe")).unwrap(),
            expected,
            "{backend}"
        );
    }
}

#[test]
fn same_named_generate_arms_cannot_select_an_observation_type() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    b.put(
        "dut.sv",
        "module dut(input a,output q);
            localparam P=0;
            if (P) begin : g real state=1.25; end
            else begin : g logic [3:0] state=4'bxxx1; end
            assign q=a;
        endmodule",
    );
    let map = extended(&OBS.replace(r#""path":"state""#, r#""path":"g.state""#));
    let r = b.cosim(&map, "icarus", &[], 3);
    assert!(r["diagnostics"].array()[0]["message"]
        .string()
        .contains("ambiguous block g"));
}
