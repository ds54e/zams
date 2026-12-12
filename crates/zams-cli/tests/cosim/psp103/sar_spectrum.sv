`timescale 1ps/1fs
module sar_spectrum(input cmp, output reg [2:0] trial, output wire [3:0] trim,
                    output reg ready);
    assign trim = 4'd8;
    integer bitno;
    initial begin
        ready = 0;
        repeat (32) begin
            trial = 0;
            #100;
            for (bitno=2; bitno>=0; bitno=bitno-1) begin
                trial[bitno] = 1;
                #400;
                if ($isunknown(cmp)) $fatal(1, "unknown comparator decision");
                trial[bitno] = cmp;
            end
            ready <= 1;
            #100 ready <= 0;
        end
    end
endmodule
