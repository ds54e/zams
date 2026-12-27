* spec on v(out), device limit on v(b)
.param d1=agauss(0,0.05,1) d2=agauss(0,0.05,1)
V1 out 0 {1+d1}
R1 out 0 1k
V2 b 0 {1+d2}
R2 b 0 1k
.tran 0.1n 1n
.assert v(b) max=0.5
.end
