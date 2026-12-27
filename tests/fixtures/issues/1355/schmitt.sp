Schmitt stage, input set by a swept resistor
V1 a 0 1
V2 b 0 -1
Ra a in 1k
R9 in b 1k
B1 out 0 V=tanh(5*(v(in)+0.6*v(out)))
RL out 0 1k
.dc R9 3k 200 -200
.print dc v(in) v(out)
.meas dc vmid find v(out) at=1000
.end
