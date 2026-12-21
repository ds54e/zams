`ifdef ENABLE
module Middle(input logic tick, clear_n, output logic divided);
    wire feedback;
    `LEAF core(`CONNECT(vco, tick), .rst_n(clear_n), .feedback(feedback));
    assign divided = feedback ^ `INVERT;
endmodule
`endif
