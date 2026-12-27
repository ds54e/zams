vco with an RC filtered tuning line
L1 a 0 1u
R1 a 0 1k
B1 a 0 I=-8e-3*v(a)+3e-3*v(a)**3
C1 a 0 0.7n
D1 a x dv
.model dv d(is=1e-15 cjo=600p vj=0.8 m=0.5)
Vtune t 0 DC 3
Rx t x 100k
Cx x 0 10n
In 0 x DC 0
Rk a k 100
Ck k 0 1p
.ic v(k)=0.5
.tran 0.5n 20u
.end
