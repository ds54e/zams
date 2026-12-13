simulator lang=spectre
// First-party predictive inverter
model nch mos1 type=n kp=200u vto=0.35 lambda=0.02
model pch mos1 type=p kp=100u vto=-0.35 lambda=0.02
Mn (out in 0 0) nch w=1u l=0.1u
Mp (out in dd dd) pch w=2u l=0.1u
simulator lang=spice
Vdd dd 0 1
Vin in 0 PWL(0 0 1n 0 1.1n 1)
Cload out 0 10f
.tran 10p 2n
.end
