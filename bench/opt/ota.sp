* ota sizing
.param proc=1 rail=1.8
.param wi=4u li=0.6u ib=30u wp=10u lp=0.6u wo=5u lo=0.8u wl=8u ll=0.6u cl=3p cc=0.5p nf=2
Vdd dd 0 {rail}
.model n nmos level=1 vto=0.4 kp={180u*proc} lambda=0.03
.model p pmos level=1 vto=-0.42 kp={90u*proc} lambda=0.04
.model nb.1 nmos level=1 lmin=0.1u lmax=5u wmin=0.05u wmax=3u vto=0.45 kp={180u*proc} lambda=0.03
.model nb.2 nmos level=1 lmin=0.1u lmax=5u wmin=3u wmax=100u vto=0.4 kp={180u*proc} lambda=0.03
Vp pos 0 0.9 ac 1
Vn neg 0 0.9
Itail tail 0 {ib}
M1 a pos tail 0 n w={wi} l={li}
M2 b neg tail 0 n w={wi} l={li}
M3 a a dd dd p w={wp} l={lp}
M4 b a dd dd p w={wp} l={lp}
M5 out b 0 0 nb w={wo/nf} l={lo} m={nf}
M6 out a dd dd p w={wl} l={ll}
Cc b out {cc}
Cl out 0 {cl}
.end
