Dual LDO with a finite return impedance
.option reltol=1e-8 vntol=1e-10 abstol=1e-14 method=trap
Iss 0 vss 10m
Rss vss 0 16
Rleak out 0 2k
Rload out vss 300
C_decap out vss 2p
.tran 1p 320p 0 0.05p
.end
