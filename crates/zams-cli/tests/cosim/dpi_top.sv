`timescale 1fs/1fs
module dpi_top;
    import zams_dpi::*;
    string senses;
    longint ack;
    time delay_fs;
    initial begin
        senses = zams_open(0);
        if (senses != "1") $fatal(1, "bad initial sense");
        ack = zams_drive(0, "xz");
        if (ack != -2) $fatal(1, "bad private grant");
        delay_fs = zams_deadline_delay_fs($time);
        if (delay_fs != 2 * QUANTUM_FS) $fatal(1, "bad private delay");
        #(delay_fs);
        ack = zams_renew(zams_tick($time));
        if (ack != 4) $fatal(1, "bad renewal grant");
        senses = zams_open(zams_tick($time));
        if (senses != "0") $fatal(1, "bad preemption sense");
        ack = zams_drive(2, "01");
        if (ack != 4) $fatal(1, "bad public grant");
        #(QUANTUM_FS + 1);
        delay_fs = zams_align_delay_fs($time);
        if (delay_fs != QUANTUM_FS - 1) $fatal(1, "bad alignment");
        #(delay_fs);
        senses = zams_open(zams_tick($time));
        if (senses != "x") $fatal(1, "bad final sense");
        ack = zams_drive(STOP_TICK, "10");
        if (ack != STOP_TICK) $fatal(1, "bad stop ACK");
        $finish;
    end
endmodule
