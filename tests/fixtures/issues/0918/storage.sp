DC divider with storage mismatch
V1 in 0 DC 1 AC 1
R1 in x {agauss(1k,10,1)}
L1 x out {agauss(1u,0.01u,1)}
R2 out 0 2k
C1 out 0 {agauss(1p,0.01p,1)}
D1 0 out DM
.model DM D(cjo={agauss(1p,0.01p,1)})
.ac lin 1 1meg 1meg
.end
