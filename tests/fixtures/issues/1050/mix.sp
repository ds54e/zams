LO tripler and a fifth-order mixer
Vlo lo 0 SIN(0 1 100meg)
B3 m 0 V=3*v(lo)-4*v(lo)*v(lo)*v(lo)
Rm m 0 1k
Rn x 0 1k
B1 out 0 V=v(x)*(1+16*v(m)^5-20*v(m)^3+5*v(m))
.tran 10p 40n
.end
