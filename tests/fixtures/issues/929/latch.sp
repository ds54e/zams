transmission gate latch, transparent while clk is high
.model n nmos level=1 vto=0.35 kp=300u lambda=0.1 tox=2n cgso=0.2n cgdo=0.2n
.model p pmos level=1 vto=-0.35 kp=120u lambda=0.1 tox=2n cgso=0.2n cgdo=0.2n
M1 bar clk 0 0 n w=0.5u l=0.05u
M2 bar clk vdd vdd p w=1.2u l=0.05u
M3 x clk d 0 n w=0.5u l=0.05u
M4 x bar d vdd p w=1.2u l=0.05u
M5 xb x 0 0 n w=0.5u l=0.05u
M6 xb x vdd vdd p w=1.2u l=0.05u
M7 q xb 0 0 n w=0.5u l=0.05u
M8 q xb vdd vdd p w=1.2u l=0.05u
M9 x bar q 0 n w=0.5u l=0.05u
M10 x clk q vdd p w=1.2u l=0.05u
.end
