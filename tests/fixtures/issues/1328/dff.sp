* transmission-gate DFF
.model n nmos level=54 vth0=.5  k1=.53 k2=-.0186 rbodymod=1
.model p pmos level=54 vth0=-.5 k1=.53 k2=-.0186 rbodymod=1
.subckt inv a y vdd
mn1 y a 0 0 n w=0.65u l=0.15u
mp1 y a vdd vdd p w=1u l=0.15u
.ends
.subckt tg a y en bar vdd
mn1 y en a 0 n w=0.65u l=0.15u
mp1 y bar a vdd p w=1u l=0.15u
.ends
x1 clk cb vdd inv
x2 cb c vdd inv
x3 d m cb c vdd tg
x4 m n vdd inv
x5 n k vdd inv
x6 k m c cb vdd tg
x7 n s c cb vdd tg
x8 s q vdd inv
x9 q j vdd inv
xa j s cb c vdd tg
.end
