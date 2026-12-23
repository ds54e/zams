* level sizing
.param proc=1 rail=1.8
.param wn=3u ln=0.6u wp=3u lp=0.8u wo=6u lo=0.6u wu=8u lu=0.6u ca=0.2p cb=0.2p cl=1p nf=2
Vdd dd 0 {rail}
.model n nmos level=1 vto=0.4 kp={180u*proc} lambda=0.03
.model p pmos level=1 vto=-0.42 kp={90u*proc} lambda=0.04
.model nb.1 nmos level=1 lmin=0.1u lmax=5u wmin=0.05u wmax=3u vto=0.45 kp={180u*proc} lambda=0.03
.model nb.2 nmos level=1 lmin=0.1u lmax=5u wmin=3u wmax=100u vto=0.4 kp={180u*proc} lambda=0.03
Vin in 0 pulse(0 1.2 1n 0.1n 0.1n 12n 24n)
Vib ib 0 pulse(1.2 0 1n 0.1n 0.1n 12n 24n)
Mn1 a in 0 0 n w={wn} l={ln}
Mn2 b ib 0 0 n w={wn} l={ln}
Mp1 a b dd dd p w={wp} l={lp}
Mp2 b a dd dd p w={wp} l={lp}
Mn3 out b 0 0 nb w={wo/nf} l={lo} m={nf}
Mp3 out b dd dd p w={wu} l={lu}
Ca a 0 {ca}
Cb b 0 {cb}
Cl out 0 {cl}
.tran 0.1n 4n
.end
