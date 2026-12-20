module LineMacro(output logic [31:0] y);
    assign y = `__LINE__;
endmodule
