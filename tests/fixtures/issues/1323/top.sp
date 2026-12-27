* one MOS and one resistor in a stitched cell
V1 vdd 0 1.8
Vg g 0 1
X1 vdd g out amp
.model nch nmos level=1 vto=0.5 kp=200u
.subckt amp d g s
M1 d g s 0 nch w=2u l=1u
R1 s 0 10k
.ends
.op
.tran 1n 2n
.end
