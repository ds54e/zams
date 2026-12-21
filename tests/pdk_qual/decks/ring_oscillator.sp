Three-stage CMOS ring with a single startup current pulse
.model nch nmos level=1 vto=0.45 kp=200u lambda=0.02
.model pch pmos level=1 vto=-0.45 kp=100u lambda=0.02
.subckt inv in out rail
Mn out in 0 0 nch w=2u l=1u
Mp out in rail rail pch w=4u l=1u
Cload out 0 80f
.ends inv
Vdd rail 0 1.8
X1 out a rail inv
X2 a b rail inv
X3 b out rail inv
Ikick out 0 PWL(0 0 50p 0 100p 400u 200p 400u 250p 0)
.tran 100p 8n 0 10p
.end
