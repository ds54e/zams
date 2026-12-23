* filter sizing
.param proc=1 rail=1.8
.param r1=8k r2=8k r3=8k r4=8k c1=10p c2=10p c3=10p c4=10p rf=10k rg=20k
Vdd dd 0 {rail}

Vin in 0 0 ac 1
R1 in a {r1*proc}
R2 a b {r2*proc}
C1 a x {c1}
C2 b 0 {c2}
E1 x 0 b x 1000
R3 x c {r3*proc}
R4 c d {r4*proc}
C3 c out {c3}
C4 d 0 {c4}
E2 out 0 d fb 1000
Rf out fb {rf}
Rg fb 0 {rg}
.end
