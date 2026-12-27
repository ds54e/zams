analysis guards
.param full=0
V1 in 0 6
R1 in out 1k
R2 out 0 1k
.if (full)
.tran 1n 5n
.ac lin 2 1k 2k
.noise v(out) V1 lin 2 1k 2k
.meas tran peak max v(out)
.include missing.inc
.else
.op
.endif
.if (full==0)
.include an.inc
.else
.dc V1 1 4 1
.endif
.if (full)
.op
.endif
.end
