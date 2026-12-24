Voltage mode synchronous buck
Vin in 0 12
Vctrl ctrl 0 0.5
Vramp ramp 0 pulse(1 0 5n 10n 970n 1p 1u)
Shi in sw ctrl ramp swm off
Slo sw 0 ramp ctrl swm on
.model swm sw(ron=0.02 roff=1meg vt=0 vh=0)
L1 sw out 10u
C1 out 0 10u
Rload out 0 6
.tran 2n 100u
.end
