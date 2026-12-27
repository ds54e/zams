resistor sweep
V1 a 0 1
R1 ctl 0 1k
R2 a ctl 1k
S1 out 0 ctl 0 sw
.model sw sw vt=0.5 vh=0.2 ron=1 roff=1g
Vdd vdd 0 1
RL vdd out 1k
.dc R1 4k 250 -750
.print dc v(ctl) v(out)
.meas dc vmid find v(out) at=1000
.end
