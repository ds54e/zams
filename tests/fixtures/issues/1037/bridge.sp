Bridge with one random resistor
.param k=agauss(1,0.01,1)
.subckt cell i o
Ra i o {1k*k}
Rb o 0 1k
.ends
V1 in 0 1
Xdut in out cell
R3 in ref 1k
R4 ref 0 1k
.dc V1 0 1 0.5
.end
