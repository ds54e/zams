* diff sizing
.param proc=1 rail=1.8
.param wi=4u li=0.6u ib=25u ra=15k rb=15k ca=2p cb=2p rx=30k ry=30k cc=0.1p
Vdd dd 0 {rail}
.model n nmos level=1 vto=0.4 kp={180u*proc} lambda=0.03
.model p pmos level=1 vto=-0.42 kp={90u*proc} lambda=0.04
Vp pos 0 0.9 ac 1
Vn neg 0 0.9
Itail tail 0 {ib}
M1 a pos tail 0 n w={wi} l={li}
M2 b neg tail 0 n w={wi} l={li}
Ra dd a {ra}
Rb dd b {rb}
Rx a 0 {rx}
Ry b 0 {ry}
Ca a 0 {ca}
Cb b 0 {cb}
Cc a b {cc}
.end
