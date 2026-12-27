`timescale 1ps/1fs
module dut(output reg q);
  initial begin q = 0; forever #250 q = ~q; end
endmodule
