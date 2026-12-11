// Preserve the default for user sources following the femtosecond pin monitor.
`timescale 1ps/1ps
`ifdef AMS_STOP_PS
// Allow every delta at the final picosecond, including a coincident drive.
`timescale 1ps/1fs
module ams_deadline;
    initial begin
        #(`AMS_STOP_PS);
        #0.001 $finish(0);
    end
endmodule
`endif
