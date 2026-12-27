* the source supplies up to 0.5 mA
V1 a 0 PWL(0 0 1u 1)
R1 a 0 2k
.tran 10n 1u
.assert i(V1) 0.1m
.end
