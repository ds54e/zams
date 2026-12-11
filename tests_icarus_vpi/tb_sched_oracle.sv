`timescale 1ns/1ns
module top;
  reg [7:0] din;
  reg dout;
  integer dout_edges;
  integer t7_seen;
  integer t10_seen;

  initial begin
    din = 8'h00;
    dout = 1'b0;
    dout_edges = 0;
    t7_seen = 0;
    t10_seen = 0;

    // t=2: NBA update must be observed in cbReadWriteSynch (post-NBA quiescence), NOT pre-NBA.
    #2;
    din <= 8'hA5;

    // t=4: change din to cancel pending cbAfterDelay at t=10 and reschedule for t=7.
    #2;
    din <= 8'h5A;

    #12;
    $display("SV_CANCEL dout=%0d edges=%0d t7=%0d t10=%0d", dout, dout_edges, t7_seen, t10_seen);
    if (dout !== 1'b1 || dout_edges !== 1 || t7_seen !== 1 || t10_seen !== 0) begin
      $display("SV_CANCEL_FAIL");
      $finish_and_return(1);
    end
    $display("SV_CANCEL_PASS");
    $finish;
  end

  always @(dout) begin
    if ($time > 0) begin
      dout_edges = dout_edges + 1;
      if ($time == 7) t7_seen = t7_seen + 1;
      if ($time == 10) t10_seen = t10_seen + 1;
      $display("SV_EDGE t=%0t dout=%0d", $time, dout);
    end
  end
endmodule
