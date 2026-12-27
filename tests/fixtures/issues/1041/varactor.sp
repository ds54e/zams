* van der Pol LC oscillator with a varactor
L1 tank 0 1u
Rs tank 0 2k
Rk aux tank 1k
Ck aux 0 1p
C1 tank 0 C='10p*(1+0.05*v(tank))'
B1 tank 0 I=-2.5m*v(tank)+1m*v(tank)*v(tank)*v(tank)
.ic v(aux)=1
.tran 0.1n 3u
.end
