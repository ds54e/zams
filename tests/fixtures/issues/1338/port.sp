RF port
P1 a 0 port=1 z0=50 dc=0.3
V2 b 0 DC 0.2 AC 1
Rb b a 1k
Ro a out 500
Rz out 0 2k
C1 out 0 10p
.tran 1n 5n
.noise V(out) V2 lin 1 1meg 1meg
.end
