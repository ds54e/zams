* Two independent mismatch draws and a ramp for the crossing measurement
.param top=agauss(1000,10,1) bottom=agauss(1000,20,1)
Vin in 0 PWL(0 1 1 0)
R1 in out {top}
R2 out 0 {bottom}
.tran 0.5 1
.meas tran peak max v(out)
.meas tran crossing when v(out)=0.495 fall=1
.end
