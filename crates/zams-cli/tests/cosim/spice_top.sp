Three-bit SAR with interchangeable controller and DAC
.subckt controller in cmp b0 b1 b2
.include "reference.inc"
.ends
.subckt controller__rtl in cmp b0 b1 b2
* Each 50 ohm logic driver sees a 4950 ohm load.
R0 b0 0 4950
R1 b1 0 4950
R2 b2 0 4950
.ends
.subckt dac b0 b1 b2 out
Bweighted out 0 V=(4*v(b2)+2*v(b1)+v(b0))/8
.ends
.subckt dac__svrnm b0 b1 b2 out
* The real output drives this load through 10 ohms.
Rload out 0 490
.ends
Vdd vdd 0 1
Vin in 0 0.68
Xctrl in cmp b0 b1 b2 controller
Xdac b0 b1 b2 dac dac
Berror err 0 V=0.5+v(in)-v(dac)
Rcmp err cmp 1k
Ccmp cmp 0 2f
.tran 0.1p 48p
.end
