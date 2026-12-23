* sense sizing
.param proc=1 rail=1.8
.param wi=3u li=0.6u wt=4u lt=0.5u wp=5u lp=0.6u ra=8k rb=8k ca=1p cb=1p
Vdd dd 0 {rail}
.model n nmos level=1 vto=0.4 kp={180u*proc} lambda=0.03
.model p pmos level=1 vto=-0.42 kp={90u*proc} lambda=0.04
Vp pos 0 0.95
Vn neg 0 0.85
Vclk clk 0 pulse(0 1.8 1n 100p 100p 10n 20n)
Mtail tail clk 0 0 n w={wt} l={lt}
M1 a pos tail 0 n w={wi} l={li}
M2 b neg tail 0 n w={wi} l={li}
M3 a b dd dd p w={wp} l={lp}
M4 b a dd dd p w={wp} l={lp}
Ra dd a {ra}
Rb dd b {rb}
Ca a 0 {ca}
Cb b 0 {cb}
.tran 0.1n 5n
.end
