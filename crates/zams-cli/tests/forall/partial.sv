`timescale 1ps/1ps
module top;
    ams_pins pins();
    logic [15:0] cfg;
    logic cmp;
    initial begin
        pins.configuration(cfg);
        pins.exchange(1'b0, cmp);
        #5;
        $write("checking mode %d ... ", cfg);
        pins.check(cmp == cfg[0]);
        $display("done");
        pins.result(cmp);
    end
endmodule
