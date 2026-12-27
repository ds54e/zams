divider with a DC-only table
.param rr=1k
V1 in 0 DC 1 AC 1 SIN(1 0.1 1meg)
R1 in out {rr}
R2 out 0 1k
C1 out 0 1p
.data cases rr
3k
.enddata
.dc data=cases
.hb 1meg 3
.tran 10n 2u
.end
