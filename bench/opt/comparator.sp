* comparator sizing
.param proc=1 rail=1.8
.param wi=3u li=0.6u ib=40u ra=20k rb=20k wn=3u ln=0.6u wp=7u lp=0.6u ca=0.3p cb=0.5p cl=1p
Vdd dd 0 {rail}
.model n nmos level=1 vto=0.4 kp={180u*proc} lambda=0.03
.model p pmos level=1 vto=-0.42 kp={90u*proc} lambda=0.04
Vp pos 0 pulse(0.82 0.98 1n 0.1n 0.1n 20n 40n)
Vn neg 0 0.9
Itail tail 0 {ib}
M1 a pos tail 0 n w={wi} l={li}
M2 b neg tail 0 n w={wi} l={li}
Ra dd a {ra}
Rb dd b {rb}
Ca a 0 {ca}
Cb b 0 {cb}
Mn out b 0 0 n w={wn} l={ln}
Mp out b dd dd p w={wp} l={lp}
Cl out 0 {cl}
.tran 0.2n 12n
.end
