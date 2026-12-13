Measurement disappears on the second corner
.step param k list 1 2
V1 out 0 {k}
Rload out 0 1k
.if (k==1)
.meas tran peak max v(out)
.endif
.tran 1p 2p
.end
