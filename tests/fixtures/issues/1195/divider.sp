capacitive divider
V1 in 0 pulse(0 1 1n 0.1n 0.1n 5n 20n)
C1 in b 1p
R1 b 0 1meg
.tran 0.1n 10n
.meas tran vpk max v(b)
.assert v(b) max=0.7
.end
