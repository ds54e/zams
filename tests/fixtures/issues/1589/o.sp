Switched load on a low-loss O line
V1 in 0 1
R1 in n1 300
O1 n1 0 b 0 lm
R2 b 0 50
S1 b 0 c 0 sm
Vc c 0 PULSE(0 1 5n 1n 1n 100n 200n)
.model lm ltra r=5 l=250n g=0 c=100p len=0.1
.model sm sw vt=0.5 vh=0 ron=20 roff=1meg
.tran 0.1n 30n
.meas tran v7 FIND v(b) AT=7n
.meas tran v9 FIND v(b) AT=9n
.meas tran v29 FIND v(b) AT=29n
.end
