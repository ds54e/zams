10k wire in ten sections
V1 in 0 PULSE(0 1 0 1n 1n 1 2)
R0 in n0 1k
R1 n0 n1 1k
R2 n1 n2 1k
R3 n2 n3 1k
R4 n3 n4 1k
R5 n4 n5 1k
R6 n5 n6 1k
R7 n6 n7 1k
R8 n7 n8 1k
R9 n8 o 1k
Co o 0 1f
.options rshunt=20k
.tran 1n 40n
.end
