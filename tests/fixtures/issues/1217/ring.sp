* three-stage ring oscillator, small-signal stage gain 3
.param k=3
B1 a 0 I=1m*tanh({k}*v(c))
B2 b 0 I=1m*tanh({k}*v(a))
B3 c 0 I=1m*tanh({k}*v(b))
R1 a 0 {1k*agauss(1,0.01,1)}
R2 b 0 1k
R3 c 0 1k
C1 a 0 1p
C2 b 0 1p
C3 c 0 1p
I0 a 0 PWL(0 0 0.1n 1m 0.5n 1m 0.6n 0)
.tran 10p 100n
.end
