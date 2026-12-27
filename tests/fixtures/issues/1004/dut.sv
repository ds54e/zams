`timescale 1ps/1fs
module dut(input d, output reg q);
  initial q = 0;
  always @(posedge d) begin
    q = 1;
    $write("edge ");
    $display("seen");
    $warning("checking q");
    assert(q == 0) else $error("q is wrong");
  end
endmodule
