pulse into RC and RL
V1 a 0 PULSE(0 1 0.5n 0.1n 0.1n 1n 2n)
R1 a b 1k
C1 b 0 1p
R2 b c 1k
L2 c 0 2u
.tran 0.05n 5n
.end
