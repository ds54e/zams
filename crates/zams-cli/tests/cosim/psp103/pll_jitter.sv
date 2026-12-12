`timescale 1ps/1ps
module pll(input wire feedback, input [63:0] control, output [63:0] tune,
           output reg up = 0, down = 0);
    assign tune = control;
    reg refclk = 0;
    always #210 refclk = ~refclk;

    wire reset;
    assign #2 reset = up && down;
    always @(posedge refclk or posedge reset) up <= !reset;
    always @(posedge feedback or posedge reset) down <= !reset;
endmodule
