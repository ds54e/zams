RC supply with a dotted local terminal
.subckt supply in
Rout in out.q 1k
Cout out.q 0 1p
.ends
Vref in 0 1
X.1 in supply
Vthreshold threshold 0 0.4
.tran 20p 3n
.end
