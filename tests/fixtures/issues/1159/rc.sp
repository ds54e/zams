RC discharge
C1 o 0 C='1n*(1+2*v(o))'
R1 o 0 1k
.ic v(o)=2
.tran 1n 1u uic
.end
