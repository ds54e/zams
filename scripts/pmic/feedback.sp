Voltage mode synchronous buck
Vin in 0 12
Vbias bias 0 0.56
Efb ret bias out 0 -0.01
Vprobe ret ctrl 0
Rctrl ctrl 0 1k
Vramp ramp 0 pulse(1 0 5n 10n 970n 1p 1u)
Shi in sw ctrl ramp swm off
Slo sw 0 ramp ctrl swm on
.model swm sw(ron=0.02 roff=1meg vt=0 vh=0)
L1 sw out 10u
C1 out 0 1u
Rload out 0 2
.tran 5n 100u
.end
