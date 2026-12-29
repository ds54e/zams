module Child(input logic [3:0] lhs, rhs, output logic [3:0] total);
    assign total = lhs + rhs;
endmodule

module Pair(input logic [3:0] a, b, output logic [3:0] y, z);
    assign y = a;
    assign z = a + b;
endmodule

module Sized #(parameter W = 8) (input logic [W-1:0] a, output logic [W-1:0] y);
    assign y = a;
endmodule

module Bytes(input logic [7:0] a, b, output logic [15:0] y);
    assign y = {a, b};
endmodule

module Raw(input logic [7:0] in, output logic [7:0] y);
    assign y = in;
endmodule
