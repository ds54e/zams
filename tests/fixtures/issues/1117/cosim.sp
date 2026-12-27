RC driven by a 2 GHz square wave
Vdd vdd 0 1
R1 q c 2k
C1 c 0 20f
.save v(c)
.print tran v(c) v(q,c)
.four 2g v(c)
.tran 1p 2n
.meas tran m1 max v(c)
.end
