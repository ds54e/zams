* RC step that settles at 1 V
.param r=1k
V1 a 0 PULSE(0 1 1u 1n 1n 1 2)
R1 a b {r*agauss(1,0.05,1)}
C1 b 0 1n
.tran 10n 10u
.end
