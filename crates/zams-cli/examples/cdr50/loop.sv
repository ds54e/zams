`timescale 1fs/1fs
module cdr50(input pilot, data, feedback, output reg recovered = 0);
    localparam time ui = 20000;
    localparam time origin = 64'd4294926500;
    time scheduled = origin;
    time reference_edge, returned_edge;

    always @(posedge pilot) reference_edge = $time;
    always @(posedge feedback) returned_edge = $time;

    // Compare the pilot and the clock returned through the resistive pad.
    // Apply the full signed phase error to the next oscillator period.
    initial forever begin
        #(scheduled - $time) recovered = 1;
        #(ui / 2) recovered = 0;
        scheduled = scheduled + ui + (reference_edge - returned_edge);
    end

    // Skip acquisition. Timestamp data relative to the recovered clock.
    always @(posedge data)
        if ($time >= origin + ui)
            $display("TDC %0d %0d", scheduled, $time - scheduled);
endmodule
