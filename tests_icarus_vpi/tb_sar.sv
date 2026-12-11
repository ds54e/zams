`timescale 1ns/1ns
module top #(
  parameter integer SAR_SAMPLES = 1024,
  parameter integer PERIOD = 20
);
  bit cmp;
  bit [9:0] dac_code, kept, mask;
  bit [9:0] codes [0:SAR_SAMPLES-1];
  int conversions;
  bit complete;

  initial repeat (SAR_SAMPLES) begin
    kept = 0;
    mask = 512;
    repeat (10) begin
      dac_code = kept | mask;
      #(PERIOD);
      // Sample in Inactive after all opening Active drives and before NBA/S2.
      #0;
      if (!cmp) kept = dac_code;
      mask = mask >> 1;
    end
    dac_code = kept;
    #(PERIOD);
    codes[conversions] = kept;
    conversions = conversions + 1;
  end

  initial #(SAR_SAMPLES * 11 * PERIOD) complete = 1;
  final $display("SV_SAR samples=%0d conversions=%0d first=%0d last=%0d complete=%0d",
                 SAR_SAMPLES, conversions, codes[0], codes[SAR_SAMPLES-1], complete);
endmodule
