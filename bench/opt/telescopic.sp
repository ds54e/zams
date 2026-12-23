* telescopic sizing
.param proc=1 rail=1.8
.param wi=4u li=0.6u ib=25u wp=8u lp=0.6u wn=4u ln=0.6u wc=8u lc=0.6u cl=2p rl=50k
Vdd dd 0 {rail}
.model n nmos level=1 vto=0.4 kp={180u*proc} lambda=0.03
.model p pmos level=1 vto=-0.42 kp={90u*proc} lambda=0.04
Vp pos 0 0.9 ac 1
Vn neg 0 0.9
Itail tail 0 {ib}
M1 a pos tail 0 n w={wi} l={li}
M2 b neg tail 0 n w={wi} l={li}
Vbc bc 0 1.25
Vbp bp 0 0.64
M3 x bc a 0 n w={wn} l={ln}
M4 out bc b 0 n w={wn} l={ln}
M5 x bp u dd p w={wc} l={lc}
M6 out bp v dd p w={wc} l={lc}
M7 u u dd dd p w={wp} l={lp}
M8 v u dd dd p w={wp} l={lp}
Rl out 0 {rl}
Cl out 0 {cl}
.end
