`timescale 1ns/1ps
module dut(output logic ck);
  initial begin ck = 0; #1000 ck = 1; end
endmodule
