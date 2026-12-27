* 1 mA per volt of V2
V1 a 0 PWL(0 0 20u 20)
V2 b 0 1
B1 0 o I={1n*ddt(v(a)*v(b))}
R1 o 0 1k
C1 o 0 1p
.tran 10n 13u
.end
