`timescale 1ps/1ps
module top;
    ams_pins pins();
    logic early, late;
    initial begin
        pins.sample(1'b0, 1'b1, early);
        #12 pins.sample(1'b0, 1'b1, late);
        pins.result({early,late});
    end
endmodule
