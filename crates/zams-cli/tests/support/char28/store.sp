* Level one transmission gate latch
.model n nmos level=1 vto=0.32 kp=200u
.model p pmos level=1 vto=-0.32 kp=200u
.subckt inv a y vdd
mn y a 0 0 n w=1u l=0.1u
mp y a vdd vdd p w=1u l=0.1u
cy y 0 3f
.ends
.subckt store d q en bar vdd
m1 x en d 0 n w=1u l=0.1u
m2 x bar d vdd p w=1u l=0.1u
x1 x xb vdd inv
x2 xb q vdd inv
m3 x bar q 0 n w=1u l=0.1u
m4 x en q vdd p w=1u l=0.1u
cx x 0 3f
.ends
xc clk bar vdd inv
cd d 0 3f
cc clk 0 3f
