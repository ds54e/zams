`timescale 1ps/1ps
module sar(input wire cmp, ready, output reg [2:0] trial);
    initial begin
        trial = 0;
        #10;
        if (ready !== 1'b1) $fatal(1, "missing analog ready");
        trial = 3'b100;
        #10 trial = {cmp, 2'b10};
        #10 trial = {trial[2], cmp, 1'b1};
        #10 trial[0] = cmp;
        #2 $display("SAR code %b", trial);
    end
endmodule
