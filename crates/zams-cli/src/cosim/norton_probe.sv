// Run separately so the simulator never revisits these drivers during exchanges.
`timescale 1fs/1fs
module zams_norton_probe;
    import zams_norton_pkg::*;
    norton_net canary;
    assign canary = ee_supply(1, 0.25, 2.0, 0.25);
    assign canary = ee_abs(0, 2.0, 0.0, 0.5);
    assign canary = norton_host(3.0);
    assign canary = norton_thv(1, 2.0, 4.0);
    assign canary = norton_thv(0, 1.0, 0.0);
    assign canary = norton_isrc(1, -0.5);
    assign canary = norton_isrc(1, 1e-12);
    assign canary = norton_isrc(1, 1e16);
    assign canary = norton_isrc(1, -1e16);

    initial begin
        #0;
        if ($realtobits(canary.C) !== $realtobits(0.75)
            || $realtobits(canary.up) !== $realtobits(0.125)
            || $realtobits(canary.down) !== $realtobits(0.375)
            || canary.role !== NORTON_HOST
            || $realtobits(canary.V) !== $realtobits(3.0)
            || $realtobits(canary.G) !== $realtobits(0.25)
            || $realtobits(canary.J) !== $realtobits(1e-12))
            $fatal(1, "COSIM-UDN-BACKEND: norton_net resolution failed");
        else $display("zams-norton ok");
        $finish(0);
    end
endmodule
