`timescale 1ps/1ps
module top;
    ams_pins pins();
    // Keep the simulator alive so the error cannot depend on an EOF flush.
    logic clk = 0;
    always #5 clk = !clk;
    initial begin
        pins.result(0);
        #20 pins.check(1'b1);
        #1980 pins.check(1'b0);
    end
endmodule
