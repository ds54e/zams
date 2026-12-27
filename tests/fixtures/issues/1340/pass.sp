* NMOS pass gate
.model nn nmos level=1 vto=0.4 kp=200u
VDD vdd 0 1.8
VG g 0 1.8
VI in 0 pulse(0 1.8 1n 0.1n 0.1n 100n 400n)
RI in a 40k
M1 a g out 0 nn w=2u l=0.2u
C1 out 0 1p
.tran 0.1n 110n
.end
