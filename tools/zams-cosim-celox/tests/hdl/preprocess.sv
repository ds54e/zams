`include "divider.svh"
`define ADD(x) ((x) + `OFFSET)
module Preprocessed(input logic [3:0] a, output logic [3:0] y);
    assign y = `ADD(a) + `ONE;
endmodule
