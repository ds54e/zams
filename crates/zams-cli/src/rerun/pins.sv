// Instantiate ams_pins in top. Call exchange after driving pins and whenever
// the controller samples its comparator. Bit 0 is the first --inputs node.
// Send exact integer femtoseconds so the supervisor can check its 1 ps grid.
`timescale 1fs/1fs
module ams_pins;
    `ifdef AMS_STDIN_FOPEN
    integer replies = 0;
    `else
    localparam integer replies = 32'h80000000;
    `endif
    task automatic exchange(input logic [`AMS_WIDTH-1:0] pins, output logic cmp);
        integer value;
        `ifdef AMS_STDIN_FOPEN
        if (!replies) replies = $fopen("/dev/stdin", "r");
        `endif
        $display("ZAMS_PINS %0d %b", $time, pins);
        $fflush();
        if ($fscanf(replies, "%d", value) != 1)
            $fatal(1, "analog bridge closed");
        case (value)
            0: cmp = 1'b0;
            1: cmp = 1'b1;
            2: cmp = 1'bx;
            3: cmp = 1'bz;
        endcase
    endtask
endmodule
