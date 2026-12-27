Capacitor discharge from a random initial voltage
.param vi=agauss(0.5,0.1,1)
R1 out 0 1k
C1 out 0 1n ic={vi}
.tran 10n 2u uic
.meas tran v0 find v(out) at=0
.meas tran x find v(out) at=1u
.end
