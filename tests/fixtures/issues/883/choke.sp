vco with an AC coupled tuning line damper
L1 a 0 1u
R1 a 0 1k
B1 a 0 I=-8e-3*v(a)+3e-3*v(a)**3
C1 a 0 0.7n
D1 a x dv
.model dv d(is=1e-15 cjo=600p vj=0.8 m=0.5)
Vtune t 0 DC 3
Lx t x 100m
Rz x y 10k
Vn y yy DC 0
Cz yy 0 100n
Cx x 0 1n
Rk a k 100
Ck k 0 1p
.ic v(k)=0.5
.tran 0.5n 20u
.end
