`timescale 1ps/1ps
module island_loop(input wire feedback, good, output wire up, down, output reg load = 0);
    // Pump the tuning rail up on each high half-cycle while regulated.
    // A droop reverses the pump until the pass LDO recovers.
    assign up = feedback && good;
    assign down = feedback && !good;

    // Apply the LDO load every fourth ring edge. Sample its power-good
    // receiver on intervening edges to shed the load after a droop.
    reg [1:0] divider = 0;
    always @(posedge feedback) begin
        divider <= divider + 1;
        if (!good) load <= 0;
        else if (divider == 3) load <= 1;
    end
endmodule
