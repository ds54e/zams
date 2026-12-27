diode clamp driven through a coupling capacitor
VP p 0 PULSE(0 1.8 0 1n 1n 49n 100n)
C1 p a 100p
R1 a 0 100k
D1 0 a dj
.model dj d is=1e-14 cjo=2p
.tran 1n 1u 0 2n
.meas tran x FIND v(a) AT=990n
.end
