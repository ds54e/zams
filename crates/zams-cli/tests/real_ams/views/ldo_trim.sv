`timescale 1ps/1ps
module ldo_trim(input wire above_low, above_high, output reg [3:0] trim = 0, input wire real reference, output wire real model_out);
    reg clk = 0;
    always #10000 clk = ~clk;
    always @(posedge clk) begin
        if (!above_low && trim != 15) trim <= trim + 1'b1;
        else if (above_high && trim != 0) trim <= trim - 1'b1;
    end
    // Offset and gain calibrated at midscale with the nominal load.
    assign model_out = 0.1709 + 1.727 * reference;
endmodule
