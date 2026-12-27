one capacitor on node b
V1 in 0 pulse(0 1 1n 1n 1n 20n 50n) ac 1
R1 in b 1k
C2 b 0 c='1p*(1+v(b))'
.tran 0.1n 40n
.end
