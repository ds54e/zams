divider with a temperature coefficient
V1 in 0 1
Xdut in out cell
.subckt cell i o
Ra i o 1k tc1=1m
Rb o 0 1k
.ends
.dc temp -40 125 55
.end
