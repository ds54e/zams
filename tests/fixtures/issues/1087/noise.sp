* RC noise with a limit
R1 out 0 1meg
C1 out 0 10f
.tran 1n 2u
.assert v(out) 0.1m
.meas tran vmax max v(out)
.end
