Vin in 0 5
Vclk clk 0 pulse(0 1 10n 5n 5n 495n 1u)
Shi in sw clk 0 pwm
.model pwm sw(ron=0.05 roff=1meg vt=0.5 vh=0)
Dfree 0 sw catch
.model catch d(is=1n rs=0.05)
L1 sw out 1u
C1 out 0 500n
Rload out 0 2
