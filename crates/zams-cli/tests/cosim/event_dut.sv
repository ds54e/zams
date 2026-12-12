`timescale 1ps/1fs
module dut(input sense, output reg [1:0] d);
    reg stage;
    reg clk = 0;
    initial #10 clk <= 1;
    always @(posedge clk)
        if (sense !== 1'b1) $fatal(1, "NBA clock sampled stale deadline sense");
    initial begin
        d <= 2'bxz;
        #0.001 d <= 2'bzz;     // in the first ACK window
        #2.999 d <= 2'bzx;
        #2 d <= 2'b10;         // collides with the obsolete 5 ps timer
        #6.999 d <= 2'b01;     // coalesces at 12, just before a whole ps
    end
    // A rounded timestamp in the pipe cannot reveal a 1 fs timer drift.
    always @(sense) begin
        if (sense && $realtime != 10.0) $fatal(1, "late sense");
        if (!sense && $time > 0 && $realtime != 16.0) $fatal(1, "late stop");
        stage <= sense;
    end
    always @(stage) begin
        if (stage) d <= 2'b11;
        else if ($time > 0) d <= 2'bz1;
    end
endmodule
