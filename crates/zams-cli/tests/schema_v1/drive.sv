`timescale 1ps/1fs
module drive(output [63:0] level);
    reg enabled = 0;
    initial #1 enabled = 1;
    assign level = $realtobits(enabled ? 1.0 : 0.0);
endmodule
