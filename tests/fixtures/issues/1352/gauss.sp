Gaussian with a signed exponent
.param bias=3 a=3 gain={2^-a^2}
.func g(u) {2^-u^2}
Vx x 0 {bias}
B1 b 0 V={2.718281828^-v(x)^2}
E1 e 0 VALUE={2.718281828**-v(x)**2}
B2 p 0 V={2.718281828^(-(v(x)^2))}
B3 plus 0 V={2^+v(x)**2}
B4 chain 0 V={2^v(x)^2}
B5 named 0 V={2^-a^2}
B6 literal 0 V={2**-3^2}
B7 func 0 V={g(v(x))}
Vg param 0 {gain}
R1 b 0 1k
R2 e 0 1k
R3 p 0 1k
.op
.end
