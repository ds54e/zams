module Halt(input logic clk, halt, immediate, output logic q);
    assign q = clk;
    always_ff @(posedge clk) begin
        $display("edge");
        if (halt) $finish;
    end
    always_comb if (immediate) $finish;
endmodule
