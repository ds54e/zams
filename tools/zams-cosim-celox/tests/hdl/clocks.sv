module Clocks(input logic fast, slow, clear, output logic [3:0] count, sampled);
    always_ff @(posedge fast or posedge clear)
        if (clear) count <= 0;
        else count <= count + 1'b1;
    always_ff @(posedge slow or posedge clear)
        if (clear) sampled <= 15;
        else sampled <= count;
endmodule
