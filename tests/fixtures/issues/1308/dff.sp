* static D flip-flop
.control
pre_osdi bsim4_ecl.osdi
.endc
.model n nmos level=54 vth0=.5  k1=.53 k2=-.0186 rbodymod=1
.model p pmos level=54 vth0=-.5 k1=.53 k2=-.0186 rbodymod=1
.subckt inv a y vdd
mn y a 0 0 n w=0.65u l=0.15u
mp y a vdd vdd p w=1u l=0.15u
.ends
.subckt tinv a y en enb vdd
mn2 y en x 0 n w=0.65u l=0.15u
mn1 x a 0 0 n w=0.65u l=0.15u
mp2 y enb z vdd p w=1u l=0.15u
mp1 z a vdd vdd p w=1u l=0.15u
.ends
.subckt tg a y en enb vdd
mn y en a 0 n w=0.65u l=0.15u
mp y enb a vdd p w=1u l=0.15u
.ends
xc1 clk cb vdd inv
xc2 cb c vdd inv
xm1 d m cb c vdd tinv
xm2 m n vdd inv
xm3 n m c cb vdd tinv
xs1 n s c cb vdd tg
xs2 s qb vdd inv
xs3 qb s cb c vdd tinv
xo qb q vdd inv
.end
