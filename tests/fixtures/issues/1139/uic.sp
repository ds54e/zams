integrator
V1 a 0 1
N1 o a m
R1 o 0 1k
.model m integ ic=0.25
.tran 1n 1u 0 1n uic
.meas tran x FIND v(o) AT=0.5u
.end
