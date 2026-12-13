simulator lang=spectre
// First-party predictive SRAM bitcell
model nch mos1 type=n kp=200u vto=0.35 lambda=0.02
model pch mos1 type=p kp=100u vto=-0.35 lambda=0.02
Mn1 (out qb 0 0) nch w=1u l=0.1u
Mp1 (out qb dd dd) pch w=1u l=0.1u
Mn2 (qb out 0 0) nch w=1u l=0.1u
Mp2 (qb out dd dd) pch w=1u l=0.1u
Ma (out wl bl 0) nch w=2u l=0.1u
Mb (qb wl br 0) nch w=2u l=0.1u
simulator lang=spice
Vdd dd 0 1
Vbl bl 0 PWL(0 0 1n 0 1.1n 1)
Vbr br 0 PWL(0 1 1n 1 1.1n 0)
Vwl wl 0 PWL(0 1 0.3n 1 0.4n 0 1.2n 0 1.3n 1 1.5n 1 1.6n 0)
Cq out 0 10f
Cb qb 0 10f
.tran 10p 2n
.end
