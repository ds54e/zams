`timescale 1ps/1ps
module sar(input wire cmp, output reg [2:0] trial);
    integer i;
    initial repeat (2) begin
        trial = 0;
        #250;
        for (i = 2; i >= 0; i = i - 1) begin
            trial[i] = 1;
            #1000;
            if ($isunknown(cmp)) $fatal(1, "unknown comparator decision");
            trial[i] = cmp;
        end
        $display("SAR code %b", trial);
        #50;
    end
endmodule
