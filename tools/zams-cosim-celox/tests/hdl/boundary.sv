module Boundary(
    input logic [7:0] data,
    output logic [7:0] mirror,
    input real sample,
    output real copy_sample,
    input real g_in, i_in,
    output real g_out, i_out
);
    assign mirror = data;
    assign copy_sample = sample;
    assign g_out = g_in;
    assign i_out = i_in;
endmodule

module Register(input logic clk, input logic [7:0] data, output logic [7:0] q);
    always_ff @(posedge clk) q <= data;
endmodule

module Driver(input real g_in, i_in, output real g_out, i_out);
    assign g_out = g_in - 0.5;
    assign i_out = i_in * 2.0;
endmodule

module RealMux #(parameter DEPTH = 4) (input logic [1:0] sel, input real a, b,
               output real direct, nested, same, procedural,
               output logic [3:0] merged, output logic [1:0] controller);
    typedef enum logic { A, B } state;
    localparam state FIRST = A;
    state choice;
    always_comb choice = sel ? FIRST : B;
    localparam int N = (DEPTH > 1) ? DEPTH : 1;
    localparam int AW = (N > 1) ? $clog2(N) : 1;
    typedef enum logic [AW-1:0] { OFF, PUMP, HOLD } mode;
    mode next;
    logic en;
    real vfb, vref;
    assign en = sel[1];
    assign vfb = b;
    assign vref = a;
    always_comb next = !en ? OFF : (vfb < vref) ? PUMP : HOLD;
    assign controller = next;
    assign direct = sel ? a : b;
    assign nested = (sel ? 1.0 : -1.5) + 2.0;
    typedef real voltage;
    voltage level;
    assign level = 0.6;
    assign same = sel ? level : level;
    always_comb if (sel) procedural = a; else procedural = b;
    assign merged = sel ? 4'b1100 : 4'b1010;
endmodule

module NestedRealMux(input logic [1:0] sel, input real a, b,
                     output real cm, chain);
    assign cm = sel[1] ? a + (sel[0] ? b : -b) : a;
    assign chain = sel[1] ? a : sel[0] ? a : 0.0;
endmodule

package levels;
    typedef enum logic { OFF, ON } state;
    typedef struct { real val; } item;
endpackage

module MuxTypes #(parameter type T = real)
                (input logic sel, input T a, b, output T y);
    assign y = sel ? a : b;
endmodule

module RealTypes #(parameter FIRST = levels::OFF)
                 (input logic sel, input real a, b,
                  output real field_mux, type_mux, output logic mode);
    import levels::item;
    item s, t;
    assign s.val = a;
    assign t.val = b;
    assign field_mux = sel ? s.val : t.val;
    MuxTypes u_mux (sel, a, b, type_mux);
    assign mode = sel ? FIRST : levels::ON;
endmodule

module EnumTypes(input logic sel, output logic mode, reset_mode);
    typedef enum logic { OFF, ON } state;
    typedef state state_e;
    parameter FIRST = state'(1);
    parameter RESET = FIRST;
    state choice;
    MuxTypes #(.T(state_e)) u_mux (sel, ON, OFF, choice);
    assign mode = choice;
    assign reset_mode = sel ? RESET : OFF;
endmodule

module Amp #(parameter real GAIN = 1.0) (input real a, output real y);
    assign y = GAIN * a;
endmodule

module MuxConstants #(parameter DEPTH = 4, parameter MODE = 1)
                    (input logic sel, input real a, output real y);
    logic [(DEPTH > 1 ? DEPTH : 1)-1:0] q;
    real gain;
    Amp #(.GAIN(MODE ? 2.0 : 1.0)) u_amp (a, gain);
    assign q = {DEPTH{sel}};
    assign y = q[0] ? gain : a;
endmodule

module MuxAdvance(input logic clk, rst, output logic [3:0] count, output real y);
    function automatic logic advance(inout logic [3:0] n);
        n = n + 1'b1;
        return n[0];
    endfunction
    always @(posedge clk) begin
        logic [3:0] value;
        value = count;
        if (rst) begin
            count = 0;
            y = 0.0;
        end else begin
            y = advance(value) ? 0.5 : -0.5;
            count = value;
        end
    end
endmodule

module Bus(input logic sel, oe, input logic [63:0] a, b, input real u, v,
           output logic [63:0] y, output wire [63:0] pad, output real w);
    function automatic real mid(input real a, b);
        return 0.5 * (a + b);
    endfunction
    assign w = mid(u, v);
    assign y = sel ? a : b;
    assign pad = oe ? a : 64'bz;
endmodule

module StructBus(input logic sel, input real u, v, input logic [63:0] a, b,
                 output real level, output logic [63:0] data);
    typedef struct { real val; } sample_t;
    typedef struct packed { logic [63:0] val; } word_t;
    sample_t p, q;
    word_t l, r;
    assign p.val = u;
    assign q.val = v;
    assign l.val = a;
    assign r.val = b;
    assign level = sel ? p.val : q.val;
    assign data = sel ? l.val : r.val;
endmodule

module AddSub #(parameter type T = logic [7:0])
              (input logic sub, input T a, b, output logic [8:0] y);
    assign y = sub ? a - b : a + b;
endmodule

module ArrayMux #(parameter type T = logic [7:0])
                (input logic sel, input T [3:0] a, b, output T [3:0] y);
    assign y = sel ? a : b;
endmodule

module PackedTypes(input logic sel, input logic [7:0] a, b,
                   output logic [7:0] vector_y, struct_y);
    typedef logic [7:0] octet;
    typedef struct packed { logic [3:0] hi, lo; } pair_t;
    MuxTypes #(.T(octet)) u_vector (sel, a, b, vector_y);
    MuxTypes #(.T(pair_t)) u_struct (sel, a, b, struct_y);
endmodule

module MuxGain(input logic en, input real vin, output real y, biased);
    function automatic real gain(input real v);
        real scaled;
        scaled = 2.0 * v;
        return scaled;
    endfunction
    assign y = en ? gain(vin) : 0.0;
    assign biased = en ? gain(vin) : 1.0;
endmodule

module Itor(input logic a, output logic [7:0] q, r);
    logic [3:0] code;
    localparam real SCALE = $itor(4'd10);
    real v, w;
    assign code = {a, 3'd3};
    always_comb begin
        v = $itor(code);
        w = $itor($signed(code));
    end
    assign q = $rtoi(v * SCALE);
    assign r = $rtoi(w * SCALE);
endmodule
