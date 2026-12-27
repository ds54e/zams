voltage-dependent resistors in subcircuits
V1 in 0 DC 0.8 AC 1
R1 in p 1k
X1 p q cell
X2 q 0 cell
R2 q 0 1k
.subckt cell a b
R9 a b R='10k*(1+0.1*v(a,b))'
.ends
.noise v(q) V1 lin 1 1k 1k
.end
