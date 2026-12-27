labels
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.tran 10u 1m
.alter A
R2 out 0 2k
.control
tran 1m 2m
meas tran p1 avg v(in,out)
.endc
.alter B
R2 out 0 3k
.control
tran 1m 4m
meas tran p2 avg v(in,out)
.endc
.end
