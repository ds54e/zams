module Probe(input logic a, output logic y);
    logic tap;
    assign tap = a;
    assign y = tap;
endmodule

module Branch(input logic [1:0] a, output logic [2:0] y);
    logic memory [1:0];
    assign memory[0] = a[0];
    assign memory[1] = a[1];
    wire [1:0] outs;
    Probe pair[1:0](.a(a), .y(outs));
    assign y[1:0] = outs;
    Probe single_probe(.a(memory[1]), .y(y[2]));
endmodule

module Observe(input logic [1:0] a, output logic [1:0] y);
    Probe pair[1:0](.a(a), .y(y));
    Probe offset[5:4](.a(a), .y());
    Probe singleton[0:0](.a(a[0]), .y());
    Branch branch(.a(a), .y());
    Branch branches[1:0](.a(a), .y());
endmodule
