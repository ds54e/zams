bias filter and two coupled inductors
Vref r 0 1.5
Rbias r out 100k
C1 out 0 10n
R1 in out 10
Cp in 0 100p
I1 0 in SIN(0 20m 1meg)
* separate circuit, only ground in common
Vz z1 0 0
Lz1 z2 0 1u
Lz2 z3 0 1u
Kz Lz1 Lz2 0.5
Rz3 z3 0 1k
Rz z2 0 1k
.options reltol=1e-5
.tran 100n 1m
.end
