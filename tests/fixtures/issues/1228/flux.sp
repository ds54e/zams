Series RL with sine drive
V1 a 0 SIN(0 1 300k)
R1 a x 1k
L1 x 0 flux='1u*x'
.tran 20n 5u
.meas tran at342 FIND v(x) AT=3.42u
.meas tran peak MAX v(x) FROM=2u TO=5u
.end
