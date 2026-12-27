* LC quadrature oscillator: two tanks, antisymmetric coupling
L1 a 0 1u
C1 a 0 1n
R1 a 0 1k
B1 a 0 I=-2m*tanh(2*v(a))+0.5m*tanh(2*v(b))
L2 b 0 1u
C2 b 0 1n
R2 b 0 1k
B2 b 0 I=-2m*tanh(2*v(b))-0.5m*tanh(2*v(a))
I0 a 0 PWL(0 0 1n 1m 50n 1m 51n 0)
.tran 1n 40u
.end
