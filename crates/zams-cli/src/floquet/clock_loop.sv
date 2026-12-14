// Edge-triggered tri-state PFD. The pulse widths at these pins control the pump.
`timescale 1fs/1fs
module pfd(input ref_clk, fb_clk, output bit up, dn);
    wire reset = up && dn;
    always @(posedge ref_clk or posedge reset) up <= !reset;
    always @(posedge fb_clk or posedge reset) dn <= !reset;
endmodule

// Sampled-control, unity-feedback loops around a 100 MHz locked orbit.
// phase is feedback edge lateness in cycles, voltage is filter deviation in V.
module clock_loop;
    localparam real PERIOD_FS = 1.0e7, CAP_F = 1.0e-12, ZERO_OHM = 1.0e4;
    bit ref_clk, fb_clk;
    wire up, dn;
    pfd detector(ref_clk, fb_clk, up, dn);

    realtime up_at, dn_at, up_fs, dn_fs;
    always @(posedge up) up_at = $realtime;
    always @(posedge dn) dn_at = $realtime;
    always @(negedge up) up_fs = $realtime - up_at;
    always @(negedge dn) dn_fs = $realtime - dn_at;

    integer pll, cycles, i;
    real phase, voltage, current_ua, charge_c, control_v;
    initial begin
        if (!$value$plusargs("PLL=%d", pll) ||
            !$value$plusargs("CYCLES=%d", cycles) ||
            !$value$plusargs("PHASE=%f", phase) ||
            !$value$plusargs("VOLTAGE=%f", voltage) ||
            !$value$plusargs("CURRENT=%f", current_ua))
            $fatal(1, "missing clock-loop input");
        for (i = 0; i < cycles; i = i+1) begin
            if (!pll) phase = -voltage; // VCDL slope = -1 period/V
            up_fs = 0.0;
            dn_fs = 0.0;
            fork
                #(PERIOD_FS * 0.5) ref_clk = 1;
                #(PERIOD_FS * (0.5 + phase)) fb_clk = 1;
                #(PERIOD_FS);
            join
            ref_clk = 0;
            fb_clk = 0;
            charge_c = current_ua * 1.0e-6 * (up_fs - dn_fs) * 1.0e-15;
            voltage = voltage + charge_c / CAP_F;
            if (pll) begin
                // Sample the PI filter. Hold the tuned frequency from one
                // feedback edge to the next. VCO gain is f_ref per volt.
                control_v = voltage + ZERO_OHM * charge_c / (PERIOD_FS * 1.0e-15);
                // A nonpositive frequency is an escaped perturbation. There
                // is no next edge at which to sample the return map.
                if (1.0 + control_v <= 0.0) begin
                    $display("VCO_ESCAPE");
                    $finish;
                end
                phase = phase + 1.0 / (1.0 + control_v) - 1.0;
            end else begin
                phase = -voltage;
            end
            $display("STATE %.16e %.16e", phase, voltage);
            // A growing trial may leave the local neighborhood before the
            // requested horizon. Never wrap an escaped edge into a new slot.
            if (phase > 0.05 || phase < -0.05 || voltage > 0.05 || voltage < -0.05)
                $finish;
        end
        $finish;
    end
endmodule
