CMOS Schmitt trigger, slow ramp
Vdd vdd 0 1.8
Vin in 0 PWL(0 0 1u 1.8)
R1 in a {agauss(10k,100,1)}
R2 b a 30k
Ca a 0 10f
M1 y a 0 0 nch w=2u l=0.2u
M2 y a vdd vdd pch w=4u l=0.2u
Cy y 0 5f
M3 b y 0 0 nch w=2u l=0.2u
M4 b y vdd vdd pch w=4u l=0.2u
Cb b 0 5f
.model nch nmos level=1 vto=0.5 kp=200u
.model pch pmos level=1 vto=-0.5 kp=100u
.tran 1n 1u
.end
