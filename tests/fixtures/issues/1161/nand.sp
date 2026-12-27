* NAND2
.model n nmos level=1 vto=0.32 kp=200u tox=5n
.model p pmos level=1 vto=-0.32 kp=200u tox=5n
mn1 y a k 0 n w=2u l=0.1u
mn2 k b 0 0 n w=2u l=0.1u
mp1 y a vdd vdd p w=2u l=0.1u
mp2 y b vdd vdd p w=2u l=0.1u
rl vdd 0 1meg
.end
