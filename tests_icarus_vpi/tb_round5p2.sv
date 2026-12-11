`timescale 1ns/1ns
module top;
  reg din;
  reg dout;
  integer count;
  integer ticks [0:7];
  integer vals  [0:7];

  initial begin
    din = 1'b0;
    dout = 1'b0;
    count = 0;
    #15;
    $display("SV_ROUND count=%0d ticks=%0d,%0d,%0d,%0d,%0d vals=%0d,%0d,%0d,%0d,%0d",
             count, ticks[0], ticks[1], ticks[2], ticks[3], ticks[4],
             vals[0], vals[1], vals[2], vals[3], vals[4]);
    if (count !== 5 ||
        ticks[0] !== 4 || ticks[1] !== 5 || ticks[2] !== 6 || ticks[3] !== 8 || ticks[4] !== 10 ||
        vals[0] !== 1 || vals[1] !== 0 || vals[2] !== 1 || vals[3] !== 0 || vals[4] !== 1) begin
      $display("SV_ROUND_FAIL");
      $finish_and_return(1);
    end
    $display("SV_ROUND_PASS");
    $finish;
  end

  always @(dout) begin
    if ($time > 0) begin
      ticks[count] = $time;
      vals[count] = dout;
      count = count + 1;
    end
  end
endmodule
