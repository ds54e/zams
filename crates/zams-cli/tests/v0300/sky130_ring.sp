* Supply-controlled three-stage ring
.include sky130.inc
Vctrl rail 0 1.8
.subckt inv a y vdd
Xp y a vdd vdd pf
Xn y a 0 0 nf
Cload y 0 15f
.ends
X0 out x rail inv
X1 x y rail inv
X2 y out rail inv
Ikick 0 x PWL(0 0 10p 0 12p 2m 40p 2m 42p 0)
.tran 2p 10n
.end
