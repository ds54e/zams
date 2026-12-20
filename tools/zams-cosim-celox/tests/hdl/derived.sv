module Derived(input logic clk, output logic q);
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
