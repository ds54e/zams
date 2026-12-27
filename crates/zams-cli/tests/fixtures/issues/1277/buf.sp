* buffer with a side branch
.model n nmos level=1 vto=0.32 kp=200u tox=5n cgso=0.2n cgdo=0.2n
.model p pmos level=1 vto=-0.32 kp=100u tox=5n cgso=0.2n cgdo=0.2n
.subckt inv a y vdd
mn y a 0 0 n w=1u l=0.1u
mp y a vdd vdd p w=2u l=0.1u
.ends
x1 a n vdd inv
x2 n y vdd inv
x3 n z vdd inv
cz z 0 10f
rl vdd 0 1meg
.ic v(z)=0
.end
