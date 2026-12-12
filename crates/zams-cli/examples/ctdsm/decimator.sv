`timescale 1ps/1fs
module decimator(input cmp, capture, output wire [63:0] dac_word,
                 output reg [2:0] code = 0, output reg ready = 0);
    real feedback = 0.125;
    assign dac_word = $realtobits(feedback);
    integer count = 0;
    integer ones = 0;
    always @(posedge capture) begin
        if ($isunknown(cmp)) $fatal(1, "unknown StrongARM decision");
        feedback = cmp ? 0.25 : 0.0;
        ones = ones + cmp;
        count = count + 1;
        ready <= (count == 4);
        if (count == 4) begin
            code <= ones;
            $display("CTDSM %0d %0d", $time, ones);
            count = 0;
            ones = 0;
        end
    end
endmodule
