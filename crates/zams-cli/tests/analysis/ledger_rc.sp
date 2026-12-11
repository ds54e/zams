RC discharge with an independent quiet branch
.subckt decay p
R1 p 0 1k
C1 0 p 1p
.ends
Xdecay out decay
Vquiet quiet 0 2
Rquiet quiet 0 1k
.ic v(out)=1
.options method=be
.tran 50p 1n
.end
