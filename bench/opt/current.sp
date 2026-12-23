* current sizing
.param proc=1 rail=1.8
.param wi=4u li=0.6u wo=4u lo=0.6u rs=1k ro=1k rb=40k rl=10k rg=100k m=2
Vdd dd 0 {rail}
.model n nmos level=1 vto=0.4 kp={180u*proc} lambda=0.03
.model p pmos level=1 vto=-0.42 kp={90u*proc} lambda=0.04
.model nb.1 nmos level=1 lmin=0.1u lmax=5u wmin=0.05u wmax=3u vto=0.45 kp={180u*proc} lambda=0.03
.model nb.2 nmos level=1 lmin=0.1u lmax=5u wmin=3u wmax=100u vto=0.4 kp={180u*proc} lambda=0.03
Rb dd g {rb}
Rg g 0 {rg}
M1 g g s 0 n w={wi} l={li}
Rs s 0 {rs}
M2 out g t 0 nb w={wo} l={lo} m={m}
Ro t 0 {ro}
Vmon dd load 0
Rl load out {rl}
.end
