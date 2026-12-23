* bandgap sizing
.param proc=1 rail=1.8
.param r1=100k r2=100k r3=100k r4=15k r5=100k r6=200k r7=1k r8=2k r9=200k r10=200k
Vdd dd 0 {rail}
.model j d(is={1e-15*proc})
R1 dd a {r1}
R2 dd b {r2}
Da a 0 j
Db b 0 j 8
Edelta d 0 a b 1
Ebuffer base 0 a 0 1
R3 out fb {r3}
R4 fb base {r4}
Eamp drv 0 sum fb 1k
Esum sum a d 0 1
R5 d 0 {r5}
R6 sum 0 {r6}
R7 drv mid {r7}
R8 mid out {r8}
R9 mid 0 {r9}
R10 out 0 {r10}
.end
