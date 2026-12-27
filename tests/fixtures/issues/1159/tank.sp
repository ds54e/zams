Varactor tank
C1 o 0 C='1n*(1+0.2*v(o))'
L1 o 0 1u ic=0
R1 o 0 10k
.ic v(o)=2
.tran 1n 1u uic
.end
