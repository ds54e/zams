`timescale 1ps/1fs
module sar_yield(input cmp, output reg [2:0] trial, output reg [3:0] trim);
    task convert;
        integer bitno;
        begin
            trial = 0;
            #100;
            for (bitno=2; bitno>=0; bitno=bitno-1) begin
                trial[bitno] = 1;
                #400;
                if ($isunknown(cmp)) $fatal(1, "unknown SAR decision");
                trial[bitno] = cmp;
            end
            #100;
        end
    endtask
    integer k;
    initial begin
        trim = 8;
        repeat (8) convert;
        // Apply the known midscale input and search for the largest trim
        // that leaves the comparator high against DAC code 4.
        trial = 4;
        trim = 0;
        #100;
        for (k=3; k>=0; k=k-1) begin
            trim[k] = 1;
            #400;
            if ($isunknown(cmp)) $fatal(1, "unknown trim decision");
            trim[k] = cmp;
        end
        #100;
        repeat (8) convert;
    end
endmodule
