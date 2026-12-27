* 1.6 V triangle in a 1.8 V domain
VDD vdd 0 1.8
RD vdd 0 1meg
V1 n 0 pwl(0 0 100n 1.6 200n 0 300n 0)
R1 n 0 1k
.tran 1n 100n
.end
