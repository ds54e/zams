`timescale 1ps/1fs
module top;
    ams_pins pins();
    logic cmp;
    initial begin
        pins.exchange(1'b0, cmp);
        #10.4 pins.exchange(1'b1, cmp);
    end
endmodule
