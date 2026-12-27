.model n nmos level=1 vto=0.32 kp=200u tox=5n
.model p pmos level=1 vto=-0.32 kp=200u tox=5n
.subckt nand a b y vdd
mn1 y a k 0 n w=2u l=0.1u
mn2 k b 0 0 n w=2u l=0.1u
mp1 y a vdd vdd p w=2u l=0.1u
mp2 y b vdd vdd p w=2u l=0.1u
.ends
x1 a b n1 vdd nand
x2 a n1 n2 vdd nand
x3 n1 b n3 vdd nand
x4 n2 n3 s vdd nand
mn co n1 0 0 n w=1u l=0.1u
mp co n1 vdd vdd p w=2u l=0.1u
