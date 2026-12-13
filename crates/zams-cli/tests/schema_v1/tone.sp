Single cycle with a DC offset and a unit sine
Vin out 0 SIN(2 1 1)
Rload out 0 1k
.tran 0.25 1 0 0.01
.meas tran half find v(out) at=0.5
.four 1 v(out)
.end
