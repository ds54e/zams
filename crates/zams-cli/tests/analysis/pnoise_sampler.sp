Smooth track-and-hold. A lossless variable-ratio transformer couples R to C.
* v(r) = m(t)*v(out), i(out) = m(t)*i(R), m(t)=(1-cos(2*pi*t))/2.
* The effective switch conductance and thermal PSD both scale as m(t)^2.
Vgate gate 0 SIN(0.5 0.5 1 0 0 -90)
Bsense r 0 V=v(gate)*v(out)
Bload out 0 I=-v(gate)*i(bsense)
Rheat r 0 1k
Chold out 0 1m
.ic v(out)=0
.tran 0.00390625 1
.end
