Natural RC discharge with a swept time constant and initial charge
.param resistance=3k cap=1u
.subckt load out params: r=1
R1 out 0 {r}
C1 out 0 {cap}
.ends
Xload out load r={resistance}
.step param resistance list 1k 2k 1k
.temp -20 80
.ic v(out)={1+temp/100}
.tran 5u 4m 0 2u
.meas tran interval trig v(out) val={0.8*(1+temp/100)} fall=1
+ targ v(out) val={0.4*(1+temp/100)} fall=1
.meas tran area integ v(out) from=133u to=2119u
.meas tran effective rms v(out) from=133u to=2119u
.meas tran slope deriv v(out) at=712.5u
.end
