module Masked(input logic select_z, output wire [7:0] bus);
    assign bus = select_z ? 8'b101z0101 : 8'b101x0101;
endmodule
