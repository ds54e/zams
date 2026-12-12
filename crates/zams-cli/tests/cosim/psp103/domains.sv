`timescale 1ps/1fs
module domains(output reg a, ab, input translated);
  initial begin
    a = 0; ab = 1;
    #200 a = 1; ab = 0;
    #330 a = 0; ab = 1;
    #470 a = 1; ab = 0;
  end
endmodule
