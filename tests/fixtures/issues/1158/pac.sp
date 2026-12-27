* Feedthrough capacitance written as a current law
V1 a 0 SIN(.2 .6 1e5)
V2 b 0 DC 0 AC 1
B1 0 o I={1n*ddt(v(b))}
R1 o 0 1k
R2 a 0 1k
.tran 5n 60u 0 5n
.ac lin 1 13k 13k
.end
