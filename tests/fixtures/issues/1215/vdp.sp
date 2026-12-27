* van der Pol oscillator
L1 a 0 1u
C1 a 0 1n
B1 a 0 I=-2m*v(a)+1m*v(a)*v(a)*v(a)
I0 a 0 PWL(0 0 1n 1m 50n 1m 51n 0)
.tran 1n 10u
.end
