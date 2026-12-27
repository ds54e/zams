log in .control
V1 a 0 PWL(0 1 1u 100)
R1 a 0 1k
.control
tran 10n 1u
meas tran m1 find log(v(a)) at=1u
let c=log(100)
let d=ln(100)
let e=log10(100)
print c d e
.endc
.end
