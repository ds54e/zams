`timescale 1ps/1fs
import zams_norton_pkg::*;
module mux(inout norton_net ldo[0:1]);
    logic a = 1, b = 0;
    assign ldo[0] = norton_thv(a, 1.20, 16.0);
    assign ldo[1] = norton_thv(b, 1.05, 32.0);
    initial begin
        #40 b <= 1;  // make B before breaking A
        #60 a <= 0;
        #60 b <= 0;  // both released after the 20 ps slew
        #80 a <= 1;
    end
    initial #76 $display("overlap %h %h", $realtobits(ldo[0].V), $realtobits(ldo[1].V));
endmodule
