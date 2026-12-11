`timescale 1ps/1ps
module top #(
  parameter integer PLL_NS = 10000,
  parameter integer PERIOD_PS = 25000,
  parameter integer N_DIV = 60
);
  localparam integer HALF_PS = PERIOD_PS / 2;
  localparam integer END_PS = PLL_NS * 1000;
  localparam integer REF_TOGGLES = (END_PS / HALF_PS) - 1;

  bit ref_clk, vco_clk, up, dn, divided;
  int divider, rising;
  bit complete;

  initial begin
    #(HALF_PS);
    repeat (REF_TOGGLES) #(HALF_PS) ref_clk = !ref_clk;
  end

  always @(posedge vco_clk) begin
    rising <= rising + 1;
    if (divider == N_DIV - 1) begin
      divider <= 0;
      divided <= 1;
    end else begin
      divider <= divider + 1;
      divided <= 0;
    end
  end

  wire reset = up && dn;
  always @(posedge ref_clk or posedge reset) up <= !reset;
  always @(posedge divided or posedge reset) dn <= !reset;

  initial #(END_PS) complete = 1;
  final $display("SV_PLL end_ps=%0d rising=%0d divider=%0d complete=%0d",
                 END_PS, rising, divider, complete);
endmodule
