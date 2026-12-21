CMOS inverter with finite input slew and a capacitive fan-out
.model nch nmos level=1 vto=0.45 kp=200u lambda=0.02
.model pch pmos level=1 vto=-0.45 kp=100u lambda=0.02
Vdd rail 0 1.8
Vin in 0 PULSE(0 1.8 500p 500p 500p 1n 4n)
Mn out in 0 0 nch w=2u l=1u
Mp out in rail rail pch w=4u l=1u
Cload out 0 60f
.tran 100p 4n 0 10p
.end
