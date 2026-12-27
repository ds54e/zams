comparison grouping
V1 cmd 0 1
V2 sense 0 2
B1 out 0 V={v(cmd)==v(sense)>0.5}
R1 out 0 1k
.tran 1n 3n
.print tran v(out)
.meas tran vout find v(out) at=2n
.end
