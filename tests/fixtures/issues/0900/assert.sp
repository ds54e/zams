rc
V1 a 0 DC 0 AC 1 PULSE(0 1 1n 1n 1n 50n 200n)
R1 a b 1k
C1 b 0 1p
.op
.tran 0.1n 40n
.assert v(b) max=2
.end
