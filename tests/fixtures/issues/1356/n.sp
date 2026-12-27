nested dc
V1 a 0 1
V2 b 0 1
R1 a out 1k
R2 b out 1k
.dc V1 0 2 1 V2 0 4 2
.save v(out)
.end
