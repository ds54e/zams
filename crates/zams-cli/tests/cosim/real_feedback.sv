`timescale 1ps/1fs
module controller(input real sense, output real drive);
    initial begin
        drive = 1.5;
        // Sample the settled pad before each update to avoid a zero-delay loop.
        repeat (3) #3 drive <= 1.5 - sense;
    end
endmodule
