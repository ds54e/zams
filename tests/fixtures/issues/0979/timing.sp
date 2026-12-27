Divider charge
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.tran 10u 1m
.meas tran q integ i(V1)
.alter load3
R2 out 0 3k
.control
tran 10u 3m
.endc
.alter load4
R2 out 0 4k
.control
tran 10u 5m
.endc
.end
