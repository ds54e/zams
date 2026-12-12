`timescale 1ps/1fs
// 8,224 clocked state bits. A reduction of the live lanes drives the pad.
module active_controller(input enable, output reg drive = 0);
    reg clk = 0;
    reg [5:0] cycle = 0;
    wire [256:0] taps;
    always #1 clk = ~clk;
    for (genvar i = 0; i < 257; i = i + 1) begin : lane
        reg [31:0] state = 32'h9e3779b9 * (i + 1);
        always @(posedge clk) if (enable)
            state <= {state[30:0], ^(state & 32'h80200003)};
        assign taps[i] = state[i % 32];
    end
    always @(posedge clk) begin
        cycle <= cycle + 1'b1;
        if (&cycle) drive <= ^taps;
    end
endmodule
