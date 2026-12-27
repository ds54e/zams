behavioral comparator drives a MOS gate
V1 a 0 PULSE(0 1 10n 10n 10n 40n 100n)
B1 o 0 V={v(a)>0.5?1:0}
M1 q o 0 0 nm w=10u l=1u
Vd vd 0 1.8
Rd vd q 10k
.model nm nmos level=1 vto=0.4 kp=200u tox=10n
.tran 1n 200n
.meas tran x INTEG v(q) FROM=0 TO=100n
.end
