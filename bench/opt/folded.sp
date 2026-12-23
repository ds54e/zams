* folded sizing
.param proc=1 rail=1.8
.param wi=3u li=0.6u ib=25u wp=8u lp=0.6u wc=6u lc=0.7u wn=4u ln=0.6u cl=2p rb=50k rt=35k
Vdd dd 0 {rail}
.model n nmos level=1 vto=0.4 kp={180u*proc} lambda=0.03
.model p pmos level=1 vto=-0.42 kp={90u*proc} lambda=0.04
Vp pos 0 0.9 ac 1
Vn neg 0 0.9
Itail tail 0 {ib}
M1 a pos tail 0 n w={wi} l={li}
M2 b neg tail 0 n w={wi} l={li}
Vbp bp 0 {rail-0.64}
Vbc bc 0 0.68
M3 a bp dd dd p w={wp} l={lp}
M4 b bp dd dd p w={wp} l={lp}
M5 x bc a dd p w={wc} l={lc}
M6 out bc b dd p w={wc} l={lc}
M7 x x 0 0 n w={wn} l={ln}
M8 out x 0 0 n w={wn} l={ln}
Rb out 0 {rb}
Rt dd out {rt}
Cl out 0 {cl}
.end
