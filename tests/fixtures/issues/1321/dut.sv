`timescale 1ps/1fs
module dut(output reg q, input wire s);
  initial begin q = 0; #1000 q = 1; end
  always @(posedge s) $display("rising edge of s at %0t ps", $realtime);
endmodule
