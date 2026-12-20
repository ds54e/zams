module Split(input logic clk, output logic [3:0] word, input logic [1:0] data);
    logic [1:0] q = 0;
    wire [1:0] d = data ^ {2{clk}};
    assign word = {q, d};
    always_ff @(posedge clk) q <= d;
endmodule
