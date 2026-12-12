// A forwarded 25 GHz pilot steers the recovered clock. At the middle of
// each UI the loop schedules the next rising edge using the last phase error.
`timescale 1fs/1fs
module cdr_tdc(input pilot, input data, output reg recovered = 0);
    localparam time ui = 40000;
    time scheduled = ui;
    // Match the width of time so a negative correction subtracts from scheduled.
    longint signed correction = 0;
    always @(posedge pilot)
        correction = $signed($time) - $signed(scheduled);

    initial forever begin
        #(scheduled - $time) recovered = 1;
        #(ui / 2) recovered = 0;
        scheduled = scheduled + ui + correction;
    end

    // The first UI acquires phase. Timestamp the data against the recovered
    // rising edge; both inputs have passed through analog threshold guards.
    always @(posedge data)
        if ($time >= 2 * ui)
            $display("TDC %0d %0d", scheduled, $time - scheduled);
endmodule
