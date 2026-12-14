`timescale 1ps/1ps
module top;
    ams_pins pins();
    initial begin
        pins.result(0);
        #21 pins.check(1'b1);
    end
endmodule
