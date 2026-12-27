* half adder: s has no load, co drives 5 fF
.include "cell.inc"
vdd vdd 0 1
vb b 0 1
va a 0 pwl(0 0 50p 0 150p 1)
cl co 0 5f
.tran 1p 750p 0 1p
.meas tran td when v(co)=0.5 rise=1
.end
