inverter with a coupling capacitor to a second supply
.model n nmos level=1 vto=0.32 kp=200u tox=5n
.model p pmos level=1 vto=-0.32 kp=200u tox=5n
mn y a 0 0 n w=1u l=0.1u
mp y a vdd vdd p w=1u l=0.1u
r1 vdd 0 100k
r2 aux 0 200k
c1 y aux 3f
.end
