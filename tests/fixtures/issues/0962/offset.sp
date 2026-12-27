offset parameters with nominal value 0
.param dr=0 dtmp=0 drs=0
.model dm d is=1e-14 rs={10+drs}
V1 in 0 1
R1 in a {100k+dr}
R2 a 0 100k
R3 in b 1k tc1=1m dtemp={dtmp}
R4 b 0 1k
R5 in c 1k
D1 c 0 dm
.op
.end
