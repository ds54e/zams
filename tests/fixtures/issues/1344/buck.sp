48 V asynchronous buck, 1 MHz
V2 vi 0 48
V1 ck 0 PULSE(0 1 0 10n 10n 90n 1u)
S1 vi x ck 0 s1
D1 0 x d1
L1 x o 10u
C1 o 0 10u
R1 o 0 5
.model s1 sw(vt=0.5 vh=0 ron=0.05 roff=1meg)
.model d1 d(is=1e-9 n=1.05 rs=0.02 cjo=50p)
.tran 20n 300u
.end
