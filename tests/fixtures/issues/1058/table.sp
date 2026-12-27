Divider with a one-row table
.param rr=1k load=2k
V1 in 0 DC 1 AC 1
R1 in out {rr}
R2 out 0 {load}
.data cases rr load
3k 1k
.enddata
.dc data=cases
.ac lin 1 1k 1k sweep data=cases
.tran 1n 5n sweep data=cases
.noise V(out) V1 lin 1 1k 1k sweep data=cases
.end
