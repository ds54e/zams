module Derived(input logic clk, output logic q = 0);
    logic divided = 0;
    always_ff @(posedge clk) divided <= ~divided;
    always_ff @(posedge divided) q <= ~q;
endmodule

module DerivedReset(input logic clk, a, b, output logic q);
    wire reset = a | b;
    always_ff @(posedge clk or posedge reset)
        if (reset) q <= 0;
        else q <= ~q;
endmodule

module Gated(input logic clk, enable, output logic q = 0, direct = 0);
    wire gated = clk & enable;
    always_ff @(posedge clk) direct <= ~direct;
    always_ff @(posedge gated) q <= ~q;
endmodule

module DataClock(input logic a, b, output logic q = 0);
    wire data_clock = a | b;
    always_ff @(posedge data_clock) q <= ~q;
endmodule
