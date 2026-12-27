* ideal 1 V step at 1 us, L/R = 1 us
V1 a 0 PWL(0 0 1u 0 1u 1)
R1 a o 1k
N1 o 0 m
.model m ind l=1m
.tran 1n 4u 0 0.5n
.meas tran v2 find v(o) at=2u
.end
