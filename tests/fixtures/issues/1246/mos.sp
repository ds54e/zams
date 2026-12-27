bias filter and a separate MOS
Vref r 0 1.5
Rbias r out 100k
C1 out 0 10n
R1 in out 10
Cp in 0 100p
I1 0 in SIN(0 20m 1meg)
* separate circuit, only ground in common
Vz z1 0 1
Mz z1 z1 z2 0 nm w=10u l=1u
Rz z2 0 1k
.model nm nmos(level=1 vto=0.4 kp=100u)
.options method=gear
.tran 25n 1m
.end
