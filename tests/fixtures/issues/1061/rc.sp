RC delay with a random resistor
.param z=agauss(0,1,1)
V1 in 0 PULSE(0 1 1n 1p 1p 40n 80n)
R1 in out {1k*(1+0.03*z)}
C1 out 0 1p
.tran 10p 20n
.end
