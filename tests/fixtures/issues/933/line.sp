two lossy lines, one inside a subcircuit
V1 s 0 DC 0 AC 1
RS s in 50
X1 in mid seg
O2 mid 0 out 0 ln2
RL out 0 50
.subckt seg a b
O1 a 0 b 0 ln
.ends
.model ln LTRA R=50 L=250n C=100p G=0 LEN=1
.model ln2 LTRA R=10 L=250n C=100p G=0 LEN=1
.noise v(out) V1 lin 1 1meg 1meg
.end
