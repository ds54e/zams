diode divider, net "out" comes from the SPEF
V1 in 0 DC 1
R1 in out 1k
D1 out 0 dm
R2 out 0 3k
.model dm d is=1e-15 rs=5
.op
.end
