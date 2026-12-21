`timescale 1ps/1fs
import zams_norton_pkg::*;

module rc_inverter(output logic drive, input wire high, inout norton_net out);
    // Pull the input low for 30 ps, then let Rin pull it back up.
    initial begin
        drive = 1'bz;
        #10 drive = 1'b0;
        #30 drive = 1'bz;
    end

    // A high input connects a 100 ohm path from out to ground.
    assign out = norton_thv(high, 0.0, 100.0);
endmodule
