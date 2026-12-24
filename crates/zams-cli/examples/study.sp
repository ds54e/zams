Shared divider
.param supply=1
.subckt divider in out
Ra in out {agauss(1000,10,1)}
Rb out 0 {agauss(1000,20,1)}
Cload out 0 1p
.ends
Vin in 0 DC {supply} AC 1
Xdut in out divider
.ac lin 2 1k 1meg
.end
