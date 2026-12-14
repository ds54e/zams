Divider with a reversing DC sweep and a triangular transient
.param peak=2
Vin in 0 PWL(0 0 2n 2 4n 0)
Rupper in out 1k
Rlower out 0 1k
.dc Vin LIST 0 {peak} {peak} {peak / 2} 0
.meas dc first FIND V(out) AT=1
.meas dc back WHEN V(out)=750m FALL=1
.meas dc gain DERIV V(out) WHEN V(in)=1 FALL=1
.tran 100p 4n
.meas tran sample FIND V(out) WHEN V(in)=1 RISE=1
.meas tran last_edge WHEN V(out)=250m CROSS=LAST
.meas tran slew DERIV V(out) AT=3n
.end
