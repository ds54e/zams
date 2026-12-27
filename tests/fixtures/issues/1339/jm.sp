JFET and MOS stage, both deep in the linear region
VDD vdd 0 5
VG g 0 0
VG2 g2 0 2
R1 vdd d1 20k
J1 d1 g 0 jn
R2 vdd d2 20k
M1 d2 g2 0 0 mn w=100u l=1u
.model jn njf vto=-2 beta=1m lambda=0.01
.model mn nmos vto=0.7 kp=100u lambda=0.01
.op
.end
