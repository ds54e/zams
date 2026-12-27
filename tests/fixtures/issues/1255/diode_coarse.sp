bias filter and a separate diode
Vref r 0 1.5
Rbias r out 100k
C1 out 0 10n
R1 in out 10
Cp in 0 100p
I1 0 in SIN(0 20m 1meg)
* separate circuit, only ground in common
Vz z1 0 1
Dz z1 z2 dz
Rz z2 0 1k
.model dz d(is=1e-14)
.tran 100n 1m
.end
