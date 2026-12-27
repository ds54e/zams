slow ramp plus an unrelated 1 MHz clock
V1 in 0 PWL(0 0 1m 1)
R1 in o {1k*(1+agauss(0,0.05,1))}
C1 o 0 10n
Vck ck 0 PULSE(0 1 0.998u 5n 5n 490n 1u)
Rck ck 0 1k
.tran 100n 0.6m
.end
