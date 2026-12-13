Ramp crossing
Vin in 0 PWL(0 0 1 1)
R1 in out {agauss(1000,10,1)}
R2 out 0 1k
.tran .05 1
.meas tran crossing WHEN v(out)=.3 RISE=1
.end
