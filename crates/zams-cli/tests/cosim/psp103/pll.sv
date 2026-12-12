`timescale 1ps/1ps
module pll(input wire feedback, output reg up = 0, down = 0);
    reg refclk = 0;
    always #210 refclk = ~refclk;
    always @(posedge refclk) up <= 1;
    always @(posedge feedback) down <= 1;
    always @(posedge (up && down)) begin
        #2;
        up <= 0;
        down <= 0;
    end
endmodule
