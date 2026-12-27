* low-threshold inverter
.model n nmos level=1 vto=0.15 kp=400u tox=5n
.model p pmos level=1 vto=-0.6 kp=20u tox=5n
mn y a 0 0 n w=5u l=0.1u
mp y a vdd vdd p w=0.5u l=0.1u
rl vdd 0 100k
.end
