five inverters
.model n nmos level=1 vto=0.4 kp=300u lambda=0.1 tox=3n
.model p pmos level=1 vto=-0.4 kp=100u lambda=0.1 tox=3n
.subckt inv i o v
M1 o i 0 0 n w=1u l=0.1u
M2 o i v v p w=2u l=0.1u
Cl o 0 5f
.ends
Vdd vdd 0 1.2
V1 a 0 PULSE(0 1.2 0.5n 50p 50p 2n 4n)
X1 a b vdd inv
X2 b c vdd inv
X3 c d vdd inv
X4 d e vdd inv
X5 e f vdd inv
.tran 20p 10n
.end
