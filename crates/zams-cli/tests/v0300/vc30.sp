* Tunable 50 MHz LC oscillator
Vctrl tune 0 0.04
L1 out fb 50n
Bspring fb 0 V=-v(tune)*v(out)
C1 out 0 200p
Rloss out 0 790.5694150420949
Blimit out 0 I=-.0025298221281347035*v(out)+.0016865480854231358*v(out)*v(out)*v(out)
Ikick 0 out PWL(0 0 10p 0 20p 100m 1n 100m 1.01n 0)
.tran 100p 2u
.end
