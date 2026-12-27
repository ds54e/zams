* NMOS stage with a local tnom
V1 g 0 PULSE(0 1 0.1u 200n 200n 5u 10u)
Vd d 0 2
.temp 60
X1 d g o u
.subckt u d g o
.options tnom=120
R1 d o 2k
M1 o g 0 0 nm w=2u l=1u
.model nm nmos(level=1 vto=0.4 kp=500u)
.ends
.tran 5n 1u 0 1n
.meas tran vo find v(o) at=0.9u
.end
