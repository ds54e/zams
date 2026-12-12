`timescale 1ps/1ps
module sar(input wire cmp, output reg [2:0] trial);
    initial begin
        trial = 0;
        #10;
        for (integer i = 2; i >= 0; i = i - 1) begin
            trial[i] = 1;
            #10 trial[i] = cmp;
        end
        $display("SAR code %b", trial);
    end
endmodule
