* choke driven by a sine current
I1 0 b SIN(0 1m 1meg)
L1 b x L='100u*(1+0*i(L1))'
R1 x 0 {agauss(50,3,3)}
.tran 1n 2u
.end
