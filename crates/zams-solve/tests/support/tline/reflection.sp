Differential lossless line with unequal common modes and capacitive load
Vcm1 n1 0 DC 0.4
Vcm2 n2 0 DC -0.3
Vstep drive n1 PWL(0 0.2 0.17n 0.2 0.29n 1.2 2.3n 1.2 2.46n 0.2)
Rs drive p1 25
Tlink p1 n1 p2 n2 Z0=50 TD=0.73n
Rl p2 n2 150
Cl p2 n2 2p
.options reltol=1e-6
.tran 50p 5n 0 0.1p
.control
set wr_singlescale
set wr_vecnames
set numdgt=15
run
let near = v(p1,n1)
let far = v(p2,n2)
linearize near far
wrdata ngspice47.tsv near far
.endc
.end
