`timescale 1ps/1fs
module sar(output reg ad, ad_en, ac, ac_en, bd, bd_en_n, bc, bc_en,
           input a_sda, a_scl, b_sda, b_scl);
    // Master A sends one on SDA and waits for the physical clock to rise.
    initial begin
        ad = 1; ad_en = 1; ac = 1; ac_en = 1;
        #10 ad = 0;
        #10 ac = 0;
        #10 ad = 1;
        #10 ac = 1;
        #12;
        if (a_scl !== 0) $fatal(1, "stretch failed");
        $display("SCL stretched");
        @(posedge a_scl);
        if (ad && a_sda === 0) begin
            ad_en = 0;
            ac_en = 0;
            $display("A lost arbitration");
        end else $fatal(1, "lost arbitration undetected");

        // Rejoin for the reverse release order and simultaneous handoff.
        @(posedge a_sda);
        @(negedge a_sda);
        #5 ad = 0; ad_en = 1;
        #10;
        if (a_sda !== 0) $fatal(1, "early release");
        ad <= 1;
    end

    // Master B sends zero and holds SCL beyond A's release.
    initial begin
        bd = 0; bd_en_n = 1; bc = 1; bc_en = 1;
        #12 bd_en_n = 0;
        #14 bc = 0;
        #44 bc = 1;
        @(posedge b_scl);
        if (b_sda !== 0) $fatal(1, "winning data corrupted");
        #8 bc = 0;
        #5 bd_en_n = 1;
        #40;
        if (b_sda !== 1) $fatal(1, "SDA stuck");
        bd_en_n = 0;
        @(negedge b_sda);
        #10 bd_en_n = 1;
        #5 bd_en_n <= 0;
        #10;
        if (b_sda !== 0) $fatal(1, "handoff glitch");
        bd_en_n = 1;
        bc = 1;
    end
endmodule
