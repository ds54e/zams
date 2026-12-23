`timescale 1ps/1ps
module pll #(parameter integer div_n = 4) (
    input wire vco, output reg up = 0, output reg dn = 0
, input wire real control, output wire real model_out);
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
    reg phase = 0;
    real period_ps;
    initial begin
        #30;
        forever begin
            period_ps = 1000.0 / (1.0 + 4.0 * (control - 0.815));
            if (period_ps < 400.0 || period_ps > 2000.0) period_ps = 1000.0;
            #(period_ps/2.0) phase = !phase;
        end
    end
    assign model_out = phase ? 1.8 : 0.0;
endmodule
