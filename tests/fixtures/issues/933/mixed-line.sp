Lossless O and lossy W in seg, lossy O at top level
V1 s 0 DC 0 AC 1
RS s in 50
X1 in mid seg
O2 mid 0 out 0 ln2
RL out 0 50
.subckt seg a b
O0 a 0 wire 0 ll
W1 N=1 wire 0 b 0 RLGCMODEL=segw L=1
.ends
.model ll LTRA L=250n C=100p LEN=1
.model segw W MODELTYPE=RLGC N=1 Ro=50 Lo=250n Co=100p
.model ln2 LTRA R=10 L=250n C=100p G=0 LEN=1
.noise v(out) V1 lin 1 1meg 1meg
.end
