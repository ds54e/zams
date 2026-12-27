hierarchical source names
V1 in 0 DC 2 AC 1
X1 in out cell
R9 out 0 1k
.subckt cell a b
R1 a m 1k
Vm m n DC 0.5 AC 1
R2 n b 1k
I2 0 n DC 1m
.ends
.save v(out)
.end
