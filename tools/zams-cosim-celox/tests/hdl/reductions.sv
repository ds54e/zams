module Pass(input logic [3:0] d, output logic [3:0] y);
    assign y = d;
endmodule
module Reductions(input logic clk, input logic [3:0] x,
                  output logic [3:0] comb, saved, cond, func, port_y, gen_y);
    always_comb begin
        comb = ~|x;
        if ((~&x) == 4'd1) cond = 4'd5;
        else cond = 4'd2;
    end
    always_ff @(posedge clk) saved <= ~&x;
    function automatic logic [3:0] reduce(input logic [3:0] v);
        return ~^v;
    endfunction
    assign func = reduce(x);
    Pass u(.d(~|x), .y(port_y));
    generate
        if (1) begin : active
            assign gen_y = ^~x;
        end
    endgenerate
endmodule
