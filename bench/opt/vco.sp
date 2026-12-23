* vco sizing
.param proc=1 rail=1.8
.param wn=3u wp=6u ln=0.6u lp=0.6u r1=1k r2=1k r3=1k c1=0.2p c2=0.2p c3=0.2p wc=6u lc=0.6u
Vdd dd 0 {rail}
.model n nmos level=1 vto=0.4 kp={180u*proc} lambda=0.03
.model p pmos level=1 vto=-0.42 kp={90u*proc} lambda=0.04
Vctrl ctrl 0 1.15
Mctrl vss ctrl 0 0 n w={wc} l={lc}
Ikick 0 a pulse(0 1m 0.5n 50p 50p 1n 100n)
Mn1 x c vss 0 n w={wn} l={ln}
Mp1 x c dd dd p w={wp} l={lp}
Mn2 y a vss 0 n w={wn} l={ln}
Mp2 y a dd dd p w={wp} l={lp}
Mn3 z b vss 0 n w={wn} l={ln}
Mp3 z b dd dd p w={wp} l={lp}
R1 x a {r1}
R2 y b {r2}
R3 z c {r3}
C1 a 0 {c1}
C2 b 0 {c2}
C3 c 0 {c3}
.tran 50p 6n
.end
