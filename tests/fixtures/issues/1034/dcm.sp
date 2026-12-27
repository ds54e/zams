closed-loop asynchronous buck at light load
Vin in 0 12
Vramp ramp 0 pulse(1 0 13n 10n 970n 1p 1u)
Vbias bias 0 0.34
Efb ret bias out 0 -0.01
Vprobe ret ctrl 0
Rctrl ctrl 0 1k
S1 in sw ctrl ramp sm
.model sm sw(ron=0.05 roff=1meg vt=0 vh=0)
D1 0 sw dd
.model dd d is=1e-9 rs=0.02
L1 sw out 10u
C1 out 0 4.7u
Ro out 0 50
.tran 2n 400u
.end
