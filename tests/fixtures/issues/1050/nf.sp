mixer noise figure
P1 in 0 port=1 z0=50 dc=0
Vlo lo 0 SIN(0 1 100meg)
B1 o 0 V=2*v(in)*(1+16*v(lo)^5-20*v(lo)^3+5*v(lo))
Ro o out 50
Rin in 0 50
P2 out 0 port=2 z0=50 dc=0
.end
