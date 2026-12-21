Distributed RC line with three load capacitances
.step param cload list 0.5p 1p 2p
Vin in 0 PULSE(0 1 1n 1n 1n 12n 30n)
R1 in near 1k
R2 near mid 1k
R3 mid far 1k
C1 near 0 1p
C2 mid 0 1p
C3 far 0 {cload}
.tran 1n 30n 0 100p
.end
