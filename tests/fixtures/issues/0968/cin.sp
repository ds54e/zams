switched RC
Vin in 0 1
Vclk ck 0 pulse(0 1 100n 10n 10n 490n 1u)
S1 in b ck 0 sm
.model sm sw(ron=1k roff=1meg vt=0.5 vh=0)
C1 b 0 2n
Cin in 0 10u
R2 b 0 10k
.tran 5n 10u
.end
