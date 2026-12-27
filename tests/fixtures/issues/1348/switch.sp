bias filter and a separate open switch
Vref r 0 1.5
Rbias r out 100k
C1 out 0 10n
R1 in out 10
Cp in 0 100p
I1 0 in SIN(0 20m 1meg)
* separate circuit, only ground in common
Vz z1 0 0
Sz z2 0 z1 0 sz
Rz z2 0 1k
.model sz sw(vt=0.5 vh=0 ron=1 roff=1meg)
.options reltol=1e-5
.tran 100n 1m
.end
