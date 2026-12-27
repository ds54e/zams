* cross-coupled LC oscillator, two behavioral transconductors
.param g=1.5m
L1 a 0 10n
L2 b 0 10n
Ra a 0 {1k*agauss(1,0.01,1)}
Rb b 0 1k
Ca a 0 2p
Cb b 0 2p
B1 0 a I=-({g}*v(b,a)-0.1*{g}*v(b,a)**3)
B2 0 b I=-({g}*v(a,b)-0.1*{g}*v(a,b)**3)
I0 a 0 PWL(0 0 10p 1m 200p 1m 210p 0)
.tran 10p 300n
.end
