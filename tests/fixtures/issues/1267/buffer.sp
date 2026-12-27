* a buffer driven by a ramp
Vin a 0 PWL(0 0 10n 1 20n 1)
R1 a b 1k
C1 b 0 1p
Ro q 0 10k
.tran 1n 40n
.meas tran pk max v(q)
.end
