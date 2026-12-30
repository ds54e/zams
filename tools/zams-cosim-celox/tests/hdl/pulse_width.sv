`timescale 1ps/1fs
module PulseWidth(input logic a, output logic [3:0] q);
    time rise = 0;
    initial q = 0;
    always @(posedge a) begin
        rise <= $time;
        q <= $stime / 10;
    end
    always @(negedge a)
        if (rise != 0 && $time - rise < 10) $error("pulse too short");
endmodule
