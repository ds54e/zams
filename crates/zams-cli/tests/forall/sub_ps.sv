// Both branches would report 10 at picosecond precision.
`timescale 1ps/1fs
module top;
    ams_pins pins();
    logic [15:0] cfg;
    logic cmp;
    initial begin
        pins.configuration(cfg);
        pins.exchange(1'b0, cmp);
        if (cfg[0]) #10.4;
        else #10.1;
        pins.exchange(1'b1, cmp);
        pins.result(0);
    end
endmodule
