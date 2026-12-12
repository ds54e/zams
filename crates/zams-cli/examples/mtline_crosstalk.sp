Alternating bits on a 10 cm lossless coupled pair with 50 ohm terminations
Vdata src 0 PULSE(0 1 1n 100p 100p 900p 2n)
Rdriver src tx 50
Rquiet quiet 0 50
Wpair N=2 tx quiet 0 rx victim 0 RLGCMODEL=cable L=0.1
.model cable W MODELTYPE=RLGC N=2
+ Lo=250n 40n 250n Co=100p -10p 100p
Rload rx 0 50
Rvictim victim 0 50
.tran 20p 210n
.end
