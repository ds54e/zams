// One new top-level elaboration per concrete execution.
// Send exact integer femtoseconds so the supervisor can check its 1 ps grid.
`timescale 1fs/1fs
module ams_pins;
    `ifdef AMS_STDIN_FOPEN
    integer replies = 0;
    `else
    localparam integer replies = 32'h80000000;
    `endif
    task automatic read_reply(output integer value);
        `ifdef AMS_STDIN_FOPEN
        if (!replies) replies = $fopen("/dev/stdin", "r");
        `endif
        $fflush();
        if ($fscanf(replies, "%d", value) != 1) $fatal(1, "AMS supervisor closed");
    endtask
    task automatic configuration(output logic [15:0] bits);
        integer value;
        $display("AMS_CFG");
        read_reply(value);
        bits = value;
    endtask
    task automatic sample(input logic [`AMS_WIDTH-1:0] pins, input bit por, output logic level);
        integer value;
        $display("AMS_SAMPLE %0d %0d %b", $time, por, pins);
        read_reply(value);
        level = value[0];
    endtask
    task automatic exchange(input logic [`AMS_WIDTH-1:0] pins, output logic cmp);
        sample(pins, 0, cmp);
    endtask
    task automatic check(input logic ok);
        $display("AMS_CHECK %0d %b", $time, ok);
    endtask
    task automatic result(input logic [63:0] value);
        $display("AMS_RESULT %0d %h", $time, value);
    endtask
endmodule
