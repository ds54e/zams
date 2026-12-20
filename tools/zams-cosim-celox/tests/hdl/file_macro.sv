module FileMacro(output logic [63:0] y);
    assign y = `__FILE__;
endmodule
