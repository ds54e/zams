`timescale 1ps/1ps
module pad(input wire full, output reg gate = 0, output wire real model_out);
    reg clk = 0;
    always #500 clk = !clk;
    always @(posedge clk) gate <= full;
    assign model_out = gate ? 0.0 : 1.8;
endmodule
