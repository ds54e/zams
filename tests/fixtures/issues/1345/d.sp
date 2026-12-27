DUT output drives a resistor
Vdd vdd 0 1
R1 ck 0 1k
.tran 100n 2u
.meas tran t1 when v(ck)=0.5 rise=1
.meas tran a avg v(ck)
.end
