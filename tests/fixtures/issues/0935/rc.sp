* RC low-pass, tau = 1 us, driven by a sine
.param r={1k*agauss(1,0.03,3)}
v1 in 0 DC 1 SIN(0 0.1 1Meg)
r1 in out {r}
c1 out 0 1n
.tran 1u 2u 0 2n
.end
