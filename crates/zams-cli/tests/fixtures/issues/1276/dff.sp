* transmission-gate DFF
.model n nmos level=1 vto=0.32 kp=200u tox=5n cgso=0.2n cgdo=0.2n
.model p pmos level=1 vto=-0.32 kp=100u tox=5n cgso=0.2n cgdo=0.2n
.subckt inv a y vdd
mn y a 0 0 n w=1u l=0.1u
mp y a vdd vdd p w=2u l=0.1u
.ends
.subckt tg a y en bar vdd
mn y en a 0 n w=1u l=0.1u
mp y bar a vdd p w=2u l=0.1u
.ends
.subckt latch d q en bar vdd
x1 d x en bar vdd tg
x2 x xb vdd inv
x3 xb q vdd inv
x4 q x bar en vdd tg
c1 x 0 1f
.ends
xb clk bar vdd inv
xm d m bar clk vdd latch
xs m q clk bar vdd latch
