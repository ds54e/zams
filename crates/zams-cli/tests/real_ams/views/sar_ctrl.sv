`timescale 1ps/1ps
module sar_ctrl(input wire comp_out, output reg [7:0] dac_code = 0,
                output reg sample = 0, input wire real held, input wire real trial, output wire real model_out);
    reg clk = 0;
    always #1000 clk = ~clk;

    reg [7:0] mask = 0;
    wire [7:0] accepted = comp_out ? dac_code : dac_code & ~mask;
    always @(posedge clk) begin
        if (sample) begin
            sample <= 0;
            mask <= 8'h80;
            dac_code <= 8'h80;
        end else if (mask != 0) begin
            mask <= mask >> 1;
            dac_code <= accepted | (mask >> 1);
        end else begin
            sample <= 1;
        end
    end
    assign model_out = held > trial ? 1.8 : 0.0;
endmodule
