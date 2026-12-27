* monte
.param rr=agauss(1k,100,3)
V1 a 0 1
R1 a b {rr}
R2 b 0 1k
.dc V1 0 1 1 sweep monte=3
.end
