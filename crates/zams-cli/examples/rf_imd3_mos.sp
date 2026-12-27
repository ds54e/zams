Two-tone source-degenerated MOS1 amplifier
* Open-circuit drive per tone. The output is AC coupled to a 75 ohm load.
.param peak=5m
Vdd vdd 0 1.8
Vlo mix 0 SIN(.85 {peak} 2.4g 0 0 90)
Vhi rf mix SIN(0 {peak} 2.424g 0 0 90)
Rsrc rf g1 50
Lg g1 g 2.4n
Cgs g s 0.62p
Cgd g d 0.10p
Rs s s1 8
Ls s1 0 0.55n
Rd vdd d1 2.6
Ld d1 d 3n
Cd d 0 0.86p
Dj 0 d djunc
.model djunc D(Is=1p Cjo=1p Vj=.7 M=.5)
Mn d g s s n W=120u L=0.25u
.model n NMOS(level=1 Vto=.42 Kp=250u Lambda=.12)
Cblock d out 100p
Rload out 0 75
.end
