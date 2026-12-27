* two coupled active tanks: the anti-phase orbit is unstable
L1 a 0 1u
C1 a 0 1n
R1 a 0 5k
B1 a 0 I=-2m*v(a)+1m*v(a)*v(a)*v(a)
L2 b 0 1u
C2 b 0 1n
R2 b 0 5k
B2 b 0 I=-2m*v(b)+1m*v(b)*v(b)*v(b)
Cc a b 200p
Rx a b 1.6k
.tran 1n 100u
.end
