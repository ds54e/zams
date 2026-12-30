// Exercise the companion through the digital/analog boundary. Each case must
// also reproduce its scalar probes, events and entire waveform at 4 threads.
use super::{boundary::scalar, xezim, Bench};
use std::path::Path;

fn run(b: &Bench, exe: &Path, probes: &str) -> String {
    b.compare_recordings(
        &[
            "--sv",
            "dut.sv",
            "--digital-backend",
            "xezim",
            "--digital-bin",
            exe.to_str().unwrap(),
        ],
        &["--probe", probes],
        &["4"],
    )
}

#[test]
fn open_drain_overrides_pull_through_pass_switch() {
    let Some(exe) = xezim::binary() else { return };
    let b = Bench::new();
    b.put(
        "dut.sp",
        "open drain\nVa a 0 PWL(0 1 2n 1 2.01n 0)\nRq q 0 10k\n.tran 10p 4n\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":1.0},"ports":{
        "a2d":[{"port":"a","node":"a"}],"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    for (switch, expected) in [
        ("tran(x, b);", 0.),
        ("tranif1(x, b, 1'b1);", 0.),
        ("tranif0(b, x, 1'b0); pullup(x);", 0.),
        ("tranif0(b, x, a);", 0.),
        ("tranif1(x, b, a);", 1.), // disconnect as the drain turns on
        ("tran(x, b); assign b = 1'b1;", 2.), // equal strengths still conflict
    ] {
        b.put(
            "dut.sv",
            &format!(
                "`timescale 1ps/1ps
                module sar(input wire a, output wire q);
                    wire x, b;
                    pullup(b);
                    assign x = a ? 1'bz : 1'b0;
                    {switch}
                    assign q = b;
                endmodule"
            ),
        );
        let out = run(&b, &exe, "d(q),v(q)");
        let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
        let levels: Vec<_> = log
            .lines()
            .filter_map(|s| s.split_once("\td2a\tq\t").map(|(_, v)| v))
            .collect();
        assert_eq!(levels.first(), Some(&"1"), "{switch}\n{log}");
        assert_eq!(scalar(&out, "d(q)"), expected, "{switch}");
        if expected == 0. {
            assert_eq!(levels, ["1", "0"], "{switch}\n{log}");
            assert_eq!(scalar(&out, "v(q)"), 0., "{switch}");
        }
    }
}

fn check_byte(exe: &Path, body: &str, expected: u8) {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "eight loads and a clock
Vdd vdd 0 1
Vck ck 0 PULSE(0 1 10p 1p 1p 9p 20p)
R0 q0 0 1k
R1 q1 0 1k
R2 q2 0 1k
R3 q3 0 1k
R4 q4 0 1k
R5 q5 0 1k
R6 q6 0 1k
R7 q7 0 1k
.tran 1p 45p
.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{
        "a2d":[{"port":"clk","node":"ck"}],
        "d2a":[{"port":"q","nodes":["q0","q1","q2","q3","q4","q5","q6","q7"]}]}}}"#,
    );
    b.put(
        "dut.sv",
        &format!(
            "`timescale 1ps/1ps
            module sar(input logic clk, output logic [7:0] q);
                {body}
            endmodule"
        ),
    );
    let probes: Vec<_> = (0..8).map(|i| format!("d(q[{i}])")).collect();
    let out = run(&b, exe, &probes.join(","));
    for (i, probe) in probes.iter().enumerate() {
        assert_eq!(
            scalar(&out, probe),
            f64::from(expected >> i & 1),
            "{probe} in {body}\n{out}"
        );
    }
}

#[test]
fn signed_array_elements_keep_their_declared_sign() {
    let Some(exe) = xezim::binary() else { return };
    for (expr, expected) in [("c[1]", 0xfd), ("c[1] >>> 1", 0xfe), ("c[1] * 2", 0xfa)] {
        check_byte(
            &exe,
            &format!("logic signed [3:0] a = -3, c [2]; assign c[1] = a; assign q = {expr};"),
            expected,
        );
    }
    check_byte(
        &exe,
        "logic signed [4:0] a = -3, p [2];
         logic signed [7:0] acc;
         always_comb for (int i = 0; i < 2; i++) p[i] = a;
         always_comb begin acc = 0; for (int i = 0; i < 2; i++) acc += p[i]; end
         assign q = acc;",
        0xfa,
    );
    check_byte(
        &exe,
        "logic [3:0] c [2]; assign c[1] = 4'hd; assign q = c[1];",
        0x0d,
    );
}

#[test]
fn slice_shift_count_uses_declared_loop_width() {
    let Some(exe) = xezim::binary() else { return };
    for (process, op) in [("always_comb", "="), ("always_ff @(posedge clk)", "<=")] {
        check_byte(
            &exe,
            &format!(
                "logic [1:0] p = 3;
                 logic [15:0] w = 16'h0F48;
                 {process} for (int i = 0; i < 4; i++) q[2*i +: 2] {op} w >> (i + p);"
            ),
            0x61,
        );
    }
    // Only the explicitly narrow counter makes the count wrap at four.
    for (counter, expected) in [("int", 0x08), ("logic [1:0]", 0x48)] {
        check_byte(
            &exe,
            &format!(
                "logic [1:0] p = 3;
                 logic [7:0] b = 8'h81;
                 always_comb for ({counter} i = 0; i < 2; i++) q[4*i +: 4] = b << (i * p + p);"
            ),
            expected,
        );
    }
}

#[test]
fn logical_shift_uses_full_signed_expression_width_before_truncation() {
    let Some(exe) = xezim::binary() else { return };
    for (stmt, expected) in [
        ("always_ff @(posedge clk) q <= c + (e >> 1);", 0xfc),
        ("always_comb q = (e >> 1) | c;", 0xfc),
        ("assign q = c + (e >> 1);", 0xfc),
        ("always_comb q = e >> 1;", 0x7c),
        ("always_comb q = $unsigned(c) + (e >> 1);", 0x1c),
    ] {
        check_byte(
            &exe,
            &format!("logic signed [15:0] c = 0; logic signed [5:0] e = -7; {stmt}"),
            expected,
        );
    }
}

#[test]
fn bitwise_results_obey_the_return_type_before_widening() {
    let Some(exe) = xezim::binary() else { return };
    for (sign, expr, stmt, expected) in [
        ("", "n ^ (n >> 1)", "assign q = gray(9);", 0x0d),
        ("", "n ^ (n >> 1)", "assign q = 16 + gray(9);", 0x1d),
        ("", "n & 15", "always_comb q = gray(k);", 0x09),
        ("", "n | 9", "always_ff @(posedge clk) q <= gray(k);", 0x09),
        ("signed", "n ^ (n >> 1)", "assign q = gray(9);", 0xfd),
    ] {
        check_byte(
            &exe,
            &format!(
                "int k = 9;
                 function automatic logic {sign} [3:0] gray(input int n);
                     return {expr};
                 endfunction
                 {stmt}"
            ),
            expected,
        );
    }
    check_byte(
        &exe,
        "logic signed [3:0] a = -3, b = -1; assign q = 16 + $unsigned(a & b);",
        0x1d,
    );
}

#[test]
fn function_array_queries_use_the_innermost_declaration() {
    let Some(exe) = xezim::binary() else { return };
    for stmt in ["assign q = ones(data);", "initial q = ones(data);"] {
        check_byte(
            &exe,
            &format!(
                "logic [3:0] n = 0;
                 logic [7:0] data = 8'hff;
                 function automatic logic [7:0] ones(input logic [7:0] n);
                     ones = 0;
                     for (int i = 0; i < $size(n); i++) ones = ones + n[i];
                 endfunction
                 {stmt}"
            ),
            8,
        );
    }
    check_byte(
        &exe,
        "logic [3:0] n = 0, y = 0;
         function automatic logic [7:0] bounds(input logic [7:0] n);
             logic [5:0] y;
             return (n[$left(n)] << 7) | ($high(y) << 4) | $size(y);
         endfunction
         assign q = bounds(8'h80);",
        0xd6,
    );
}

#[test]
fn indexed_fields_and_words_keep_their_expression_widths() {
    let Some(exe) = xezim::binary() else { return };
    for (stmt, expected) in [
        ("assign q = ch[1].g << 2;", 28),
        ("always_ff @(posedge clk) q <= ch[i].g << 2;", 28),
        ("assign q = (ch[1].g + ch[1].g) >> 1;", 7),
        ("assign q = (ch[1].g << 2) == 8'd28;", 1),
    ] {
        check_byte(
            &exe,
            &format!(
                "typedef struct packed {{ logic en; logic [2:0] g; logic [3:0] d; }} ch_t;
                 ch_t ch [2];
                 int i = 1;
                 initial begin ch[0] = 0; ch[1] = 8'hf0; end
                 {stmt}"
            ),
            expected,
        );
    }
    check_byte(
        &exe,
        "logic [1:0][3:0] m [2];
         logic sel = 0;
         initial m[1] = 8'ha6;
         assign q = {sel ? 4'd3 : m[1]};",
        0xa6,
    );
}

#[test]
fn packed_slices_select_elements_of_members_formals_and_locals() {
    let Some(exe) = xezim::binary() else { return };
    for decl in ["ch_t ch [2];", "ch_t [1:0] ch;"] {
        for (expr, expected) in [
            ("ch[1].tap[2:1]", 0xa5),
            ("ch[1].tap[1 +: 2]", 0xa5),
            ("$size(ch[1].tap)", 4),
        ] {
            check_byte(
                &exe,
                &format!(
                    "typedef struct packed {{ logic [1:0] lvl; logic [3:0][3:0] tap; }} ch_t;
                     {decl}
                     initial ch[1] = {{2'b01, 16'h1a53}};
                     assign q = {expr};"
                ),
                expected,
            );
        }
    }
    for body in [
        "return x[2:1];",
        "logic [3:0][3:0] y; y = x; return y[2:1];",
        "logic [0:3][3:0] y; y = x; return y[1:2];",
    ] {
        check_byte(
            &exe,
            &format!(
                "logic [3:0][3:0] m = 16'h1a53;
                 function automatic logic [7:0] mid(input logic [3:0][3:0] x);
                     {body}
                 endfunction
                 assign q = mid(m);"
            ),
            0xa5,
        );
    }
}

#[test]
fn nonblocking_writes_select_packed_lanes_of_unpacked_structs() {
    let Some(exe) = xezim::binary() else { return };
    for (write, expected) in [
        ("ch[1].code[1] <= 4'hf;", 0xf0),
        ("ch[1].code[1][3] <= 1'b1;", 0x80),
        ("ch[i].code[1] <= 4'ha; ch[i].code[0][2] <= 1'b1;", 0xa4),
    ] {
        check_byte(
            &exe,
            &format!(
                "typedef struct {{ logic en; logic [1:0][3:0] code; }} ch_t;
                 ch_t ch [2];
                 int i = 1;
                 initial ch[1].code = 0;
                 always @(posedge clk) begin {write} end
                 assign q = ch[1].code;"
            ),
            expected,
        );
    }
}

#[test]
fn overlapping_nonblocking_writes_commit_in_source_order() {
    let Some(exe) = xezim::binary() else { return };
    for (writes, expected) in [
        ("mem[2][7] <= 1; mem[2] <= 8'h25;", 0x25),
        ("mem[i][7] <= 1; mem[i] <= data;", 0x25),
        ("mem[2] <= 8'h25; mem[2][7] <= 1;", 0xa5),
        ("mem[2][7] <= 1; mem[2] <= 8'h25; mem[2][6] <= 1;", 0x65),
    ] {
        check_byte(
            &exe,
            &format!(
                "logic [7:0] mem [4], data = 8'h25;
                 int i = 2;
                 always @(posedge clk) begin {writes} end
                 assign q = mem[2];"
            ),
            expected,
        );
    }
    check_byte(
        &exe,
        "struct packed { logic [3:0] a, b; } s;
         always @(posedge clk) begin s.a[3] <= 1; s <= 8'h25; end
         assign q = s;",
        0x25,
    );
    check_byte(
        &exe,
        "typedef struct packed { logic [1:0][3:0] n; } ch_t;
         ch_t [1:0] v;
         always @(posedge clk) begin v[1].n[1] <= 4'hf; v[1] <= 8'h25; end
         assign q = v[1];",
        0x25,
    );
}

#[test]
fn overlapping_nonblocking_writes_follow_loop_iterations() {
    let Some(exe) = xezim::binary() else { return };
    check_byte(
        &exe,
        "logic [7:0] mem [4], data = 8'h25;
         always @(posedge clk)
             for (int k = 0; k < 2; k++) begin
                 mem[k+1] <= data;
                 mem[k+2][7] <= 1;
             end
         assign q = mem[2];",
        0x25,
    );
}

#[test]
fn nonblocking_word_write_follows_partial_write_in_task() {
    let Some(exe) = xezim::binary() else { return };
    for body in [
        "mem[2][7] <= 1;",
        // A persistent local keeps this call out of the bytecode inliner.
        "static int n = 0; n = n + 1; mem[2][7] <= n != 0;",
    ] {
        check_byte(
            &exe,
            &format!(
                "logic [7:0] mem [4];
                 task t(); {body} endtask
                 always @(posedge clk) begin t(); mem[2] <= 8'h25; end
                 assign q = mem[2];"
            ),
            0x25,
        );
    }
}
