* ldo sizing
.param proc=1 rail=1.8
.param wp=10u lp=1u r1=15k r2=30k r3=10k r4=1k r5=200k r6=100k r7=100k r8=1k
Vdd dd 0 {rail}
.model n nmos level=1 vto=0.4 kp={180u*proc} lambda=0.03
.model p pmos level=1 vto=-0.42 kp={90u*proc} lambda=0.04
Vref ref 0 0.8
Eerr cmd 0 fb ref 40
Rg cmd gate {r4}
Rp gate dd {r5}
Mpass ddreg gate dd dd p w={wp} l={lp}
R1 out fb {r1}
R2 fb 0 {r2}
R3 out 0 {r3}
R6 fb dd {r6}
R7 ddreg 0 {r7}
R8 ddreg out {r8}
.end
