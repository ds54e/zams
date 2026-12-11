`timescale 1ns/1ns
module top #(parameter integer SYNC_TRIPS = 20000);
  bit req, ack;
  int received;
  bit complete;
  initial repeat (SYNC_TRIPS) begin #1 req = !ack; end
  always @(ack) received = received + 1;
  initial #(SYNC_TRIPS) complete = 1;
  final $display("SV_SYNC trips=%0d received=%0d req=%0d ack=%0d complete=%0d",
                 SYNC_TRIPS, received, req, ack, complete);
endmodule
