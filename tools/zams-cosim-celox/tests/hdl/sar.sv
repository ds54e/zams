module Sar(input logic clk, rst_n, cmp, output logic [2:0] trial, output logic done);
    logic [1:0] phase;
    always_ff @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            phase <= 0;
            trial <= 0;
            done <= 0;
        end else begin
            case (phase)
                0: trial <= 3'b100;
                1: trial <= {cmp, 2'b10};
                2: trial <= {trial[2], cmp, 1'b1};
                3: trial[0] <= cmp;
            endcase
            phase <= phase + 1'b1;
            done <= phase == 3;
        end
    end
endmodule
