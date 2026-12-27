temperature sweep, falling
B1 ctl 0 V=temper/100
S1 out 0 ctl 0 sw
.model sw sw vt=0.5 vh=0.2 ron=1 roff=1g
Vdd vdd 0 1
RL vdd out 1k
.dc temp 80 20 -10
.print dc v(ctl) v(out)
.meas dc vmid find v(out) at=50
.end
