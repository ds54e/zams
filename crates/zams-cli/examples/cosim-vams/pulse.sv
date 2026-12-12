`timescale 1ps/1fs
module pulse(output reg [1:0] drive, input sense, input flag);
  initial begin
    drive = 0;
    #23 drive = 2'b11;
    #82 drive = 0;
  end
endmodule
