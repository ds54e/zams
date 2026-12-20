module Word(input logic [63:0] a, output logic [63:0] y);
    assign y = a;
endmodule

module TooWide(input logic [64:0] a, output logic [64:0] y);
    assign y = a;
endmodule

module Ranges(
    input logic [0:63] asc,
    input logic [63:0] desc,
    output logic [0:63] from_desc,
    output logic [63:0] from_asc,
    output logic [3:0] ends
);
    assign from_desc = desc;
    assign from_asc = asc;
    assign ends = {asc[0], asc[63], desc[63], desc[0]};
endmodule
