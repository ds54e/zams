Unit critically damped series RLC driven at omega=1 from rest
Vdrive in 0 SIN(0 1 0.15915494309189535)
R1 in r 2
L1 r out 1
C1 out 0 1
.tran 13m 4 0 2m
.meas tran gain find v(out) at=2.075
.meas tran slew deriv v(out) at=2.075
.meas tran slew_when deriv v(out) when v(in)=0.5 rise=1
.meas tran final_cross trig at=0.1 targ v(in) val=0.5 cross=last
.end
