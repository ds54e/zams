Differential RLC cable, mismatched source and capacitive load
Vdrive src 0 SIN(0.5 0.5 25meg 5n 0 -90)
Rsrc src a 32
Olink a 0 b 0 cable
.model cable LTRA (R=10 L=250n G=0 C=100p LEN=1)
Rload b 0 90
Cload b 0 8p
.options reltol=1e-7
.tran 0.5n 60n 0 0.01n
.control
set wr_singlescale
set wr_vecnames
set numdgt=16
run
let near = v(a)
let far = v(b)
linearize near far
wrdata ltra-ngspice47.tsv near far
.endc
.end
