Ramp with a random amplitude
.param amp=agauss(1,0.1,1)
V1 a 0 PWL(0 0 1u {amp} 2u 0)
R1 a b 1k
R2 b 0 1k
.tran 10n 2u
.meas tran pk MAX v(b)
.meas tran late WHEN v(b)=0.45 RISE=1
.end
