* gate driven through 1k from a source
.model nch nmos level=1 vto=0.5 kp=200u
VDD vdd 0 1.8
VIN in 0 pulse(0 1.8 1n 0.1n 0.1n 5n 12n)
RS in g 1k
RL vdd out 5k
M1 out g 0 0 nch w=10u l=1u
CL out 0 10f
.tran 0.05n 20n
.end
