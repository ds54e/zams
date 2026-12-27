* RC low-pass, pulse edge
V1 in 0 PULSE(0 1 10n 1n 1n 100n 300n)
R1 in out 1k
C1 out 0 20p
.tran 0.5n 90n
.end
