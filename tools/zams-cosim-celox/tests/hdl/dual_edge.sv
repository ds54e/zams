module DualEdge(input logic clk, output logic rise = 0, fall = 0);
    always_ff @(posedge clk) rise <= ~rise;
    always_ff @(negedge clk) fall <= ~fall;
endmodule
