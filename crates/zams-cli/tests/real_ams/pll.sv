`timescale 1ps/1ps
module pll #(parameter integer div_n = 4) (
    input wire vco, output reg up = 0, output reg dn = 0
);
    reg refclk = 0;
    always #2000 refclk = ~refclk;

    integer count = 0;
    always @(posedge vco)
        count <= count == div_n - 1 ? 0 : count + 1;
    wire feedback = count == div_n - 1;

    wire reset = up && dn;
    always @(posedge refclk or posedge reset)
        if (reset) up <= 0;
        else up <= 1;
    always @(posedge feedback or posedge reset)
        if (reset) dn <= 0;
        else dn <= 1;
endmodule
