* coupled inductors, m=4 on the primary
V1 a 0 0 ac 1
R1 a c 100
L1 c 0 1m m=4
L2 b 0 2m
K1 L1 L2 0.4
R2 b 0 100
.ac lin 3 10k 30k
.print ac v(b)
.end
