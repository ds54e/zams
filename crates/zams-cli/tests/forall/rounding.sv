`timescale 1ps/1ps
module top;
    ams_pins pins();
    logic [15:0] cfg;
    logic cmp;
    initial begin
        pins.configuration(cfg);
        pins.exchange(1'b0, cmp);
        #10 pins.exchange(1'b0, cmp);
        pins.result({cmp,cfg[0]});
    end
endmodule
