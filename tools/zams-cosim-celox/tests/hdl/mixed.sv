module SvTop(input logic tick, output logic divided, input logic clear_n);
    wire internal_bit;
    Divider core(.vco(tick), .rst_n(clear_n), .feedback(internal_bit));
    assign divided = internal_bit;
endmodule
