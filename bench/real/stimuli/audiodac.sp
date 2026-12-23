* SPDX-License-Identifier: Apache-2.0
* OpenRCX audiodac input route. Zero initial charge on undriven neighbors.
* The SPEF omits pin capacitance, so add a load at the receiver.
Vdriver drive 0 pulse(0 1.8 100p 50p 50p 500p 1.2n)
Rdriver drive clk_i 75
Cgate clkbuf_0_clk_i:a 0 12f
.tran 10p 1n 0 10p uic
.end
