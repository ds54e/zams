bad draw during circuit construction
.param g0=agauss(0,1,1)
V1 a 0 0.1
R1 a 0 1k
D1 a 0 diode
.model diode D(is={1e-14*(1-g0)})
.tran 1n 2n
.end
