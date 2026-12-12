`timescale 1ps/1fs
module pll_rnm(input [63:0] feedback, output [63:0] up, down);
    reg refclk = 0, fbclk = 0, source_on = 0, sink_on = 0;
    always @(feedback) begin
        if ($bitstoreal(feedback) >= 0.6) fbclk <= 1;
        if ($bitstoreal(feedback) <= 0.4) fbclk <= 0;
    end
    always #210 refclk = ~refclk;
    always @(posedge refclk) source_on <= 1;
    always @(posedge fbclk) sink_on <= 1;
    always @(posedge (source_on && sink_on)) begin
        #2;
        source_on <= 0;
        sink_on <= 0;
    end
    assign up = $realtobits(source_on ? 1.2 : 0.0);
    assign down = $realtobits(sink_on ? 1.2 : 0.0);
endmodule
