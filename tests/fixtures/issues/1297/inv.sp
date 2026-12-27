* Ideal inverter
V1 s 0 PULSE(0 1.8 0.1u 50n 50n 0.4u 1u)
N1 s o 0 mm
.model mm inv
R1 o 0 1k
.tran 5n 2u
.end
