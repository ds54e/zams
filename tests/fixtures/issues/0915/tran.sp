Transient
V1 a 0 PWL(0 0 1n 1) AC 1
R1 a c 100
C1 c 0 1n m=3
.noise v(c) v1 lin 1 1meg 1meg
.tran 1n 100n
.end
