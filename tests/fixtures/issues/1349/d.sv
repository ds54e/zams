`timescale 1ps/1fs
module dut(output logic ck, input logic d, output logic q);
  initial begin ck = 0; #3800 ck = 1; end
  always @(posedge ck) q <= d;
endmodule
