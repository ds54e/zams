`timescale 1ps/1fs
import zams_norton_pkg::*;

module sar_adc(input wire keep, inout norton_net dac);
    logic [3:0] trial;

    // The currents add across 1 kohm, giving 62.5 mV per count.
    assign dac = norton_isrc(trial[3], 500e-6);
    assign dac = norton_isrc(trial[2], 250e-6);
    assign dac = norton_isrc(trial[1], 125e-6);
    assign dac = norton_isrc(trial[0], 62.5e-6);

    initial begin
        trial = 4'b0000;
        for (int i = 3; i >= 0; i--) begin
            trial[i] = 1'b1;
            #10 trial[i] = keep;
        end
        $display("SAR code %b", trial);
    end
endmodule
