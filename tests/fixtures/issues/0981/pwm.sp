PWM switch, RC filter, 0 V loop probe
Vin in 0 5
Vb b 0 0.5
E1 r b out 0 -0.05
Vp r g 0
Rg g 0 1k
Vramp ramp 0 pulse(1 0 5n 10n 970n 1p 1u)
S1 in sw g ramp sm
R2 sw 0 100
.model sm sw(ron=1 roff=1meg vt=0 vh=0)
R1 sw out 100
C1 out 0 100n
.tran 10n 100u
.end
