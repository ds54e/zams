* the same primary as four parallel inductors
V1 a 0 0 ac 1
R1 a c 100
L1a c 0 1m
L1b c 0 1m
L1c c 0 1m
L1d c 0 1m
L2 b 0 2m
K1a L1a L2 0.4
K1b L1b L2 0.4
K1c L1c L2 0.4
K1d L1d L2 0.4
R2 b 0 100
.ac lin 3 10k 30k
.print ac v(b)
.end
