module SvTop(input logic tick, output logic divided, input logic clear_n);
    pll_Divider core(.vco(tick), .rst_n(clear_n), .feedback(divided));
endmodule
