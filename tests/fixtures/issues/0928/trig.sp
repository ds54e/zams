trig in .control
V1 a 0 PWL(0 0 1u 1 2u 1)
R1 a 0 1k
.control
tran 10n 2u
let k=sin(1)
print k
let t=atan(1)
print t
let q=cos(2*pi*1meg*time)
meas tran m_cos find q at=0.5u
.endc
.end
