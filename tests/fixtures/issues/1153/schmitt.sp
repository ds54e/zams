CMOS Schmitt trigger, falling input
Vdd vdd 0 1.8
Vin in 0 0
R1 in x {agauss(10k,100,1)}
R2 out x {agauss(20k,200,1)}
M1 y x 0 0 nch w=10u l=0.5u
M2 y x vdd vdd pch w=20u l=0.5u
M3 out y 0 0 nch w=1000u l=0.5u
M4 out y vdd vdd pch w=2000u l=0.5u
.model nch nmos level=1 vto=0.5 kp=200u
.model pch pmos level=1 vto=-0.5 kp=100u
.dc Vin 1.8 1.0 -0.2
.end
