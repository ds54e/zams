divider with an AC sweep over a table
.param rt=2k
V1 in 0 DC 1 AC 1
R1 in out 1k
R2 out 0 {rt}
.data tbl rt
1k
3k
.enddata
.AC lin 1 1k 1k sweep data=tbl
.end
