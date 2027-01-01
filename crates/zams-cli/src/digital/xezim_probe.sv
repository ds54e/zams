`timescale 1ps/1ps
// Minimal versions of the four byte checks in tests/cosim/xezim_rtl.rs.
module zams_shift(input logic clk, output logic [7:0] q);
    logic signed [15:0] c = 0;
    logic signed [5:0] e = -7;
    always_ff @(posedge clk) q <= c + (e >> 1);
endmodule

module zams_scope(output logic [7:0] q);
    logic [3:0] n = 0;
    logic [7:0] data = 8'hff;
    function automatic logic [7:0] ones(input logic [7:0] n);
        ones = 0;
        for (int i = 0; i < $size(n); i++) ones = ones + n[i];
    endfunction
    assign q = ones(data);
endmodule

module zams_member(output logic [7:0] q);
    typedef struct packed { logic [1:0] lvl; logic [3:0][3:0] tap; } ch_t;
    ch_t ch [2];
    initial ch[1] = {2'b01, 16'h1a53};
    assign q = $size(ch[1].tap);
endmodule

module zams_lane(input logic clk, output logic [7:0] q);
    typedef struct { logic en; logic [1:0][3:0] code; } ch_t;
    ch_t ch [2];
    initial ch[1].code = 0;
    always @(posedge clk) ch[1].code[1] <= 4'hf;
    assign q = ch[1].code;
endmodule

module zams_rtl_probe;
    logic clk = 0;
    wire [7:0] a, b, c, d;
    zams_shift shift_dut(clk, a);
    zams_scope scope_dut(b);
    zams_member member_dut(c);
    zams_lane lane_dut(clk, d);
    initial begin
        #11 clk = 1;
        #10 clk = 0;
        #10 clk = 1;
        #14 $display("zams-rtl %h %h %h %h", a, b, c, d);
        $finish;
    end
endmodule
