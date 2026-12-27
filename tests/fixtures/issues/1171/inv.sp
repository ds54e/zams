* inverter at 125 C
.model n nmos level=1 vto=0.32 kp=200u tox=5n
.model p pmos level=1 vto=-0.32 kp=200u tox=5n
mn y a 0 0 n w=1u l=0.1u
mp y a vdd vdd p w=2u l=0.1u
r1 vdd 0 1meg
.temp 125
.end
