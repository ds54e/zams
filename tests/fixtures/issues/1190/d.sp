nested sweep of a 2:1 divider
.subckt divider in out
Ra in out 1k
Rb out 0 1k
.ends
Xdut in out divider
Vin in b 0
V2 b 0 0
.dc Vin 0 1 0.5 V2 0 10 5
.end
