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
