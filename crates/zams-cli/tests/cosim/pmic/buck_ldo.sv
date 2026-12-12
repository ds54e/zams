`timescale 1ns/1ps
module buck_control(input above_target, output reg high_side = 0);
    // At each 500 ns cycle, deliver a 350 ns pulse if the buck needs charge.
    initial forever begin
        #150;
        high_side <= !above_target;
        #350;
        high_side <= 0;
    end
endmodule
