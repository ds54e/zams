Coarse print step and 100 Hz source
V1 out 0 SIN(0 1 100)
.tran 1 1
.meas tran rms_out RMS V(out)
.end
