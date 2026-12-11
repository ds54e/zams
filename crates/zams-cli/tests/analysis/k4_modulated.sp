Analytical current into a parallel RC driven by exponential and modulated voltages
.param start=0.013
Vfm fm 0 SFFM(0 1 5 0.7 1 {start})
Vam am 0 AM(0 1 0.5 1 5 {start})
Vexp ex 0 EXP(0 1 {start} 0.1 0.17 0.2)
Rfm fm 0 2
Ram am 0 2
Rexp ex 0 2
Cfm fm 0 .02
Cam am 0 .02
Cexp ex 0 .02
.option method=gear
.tran .001 .25 0 .0002
.meas tran fm find i(vfm) at=.211
.meas tran am find i(vam) at=.211
.meas tran ex find i(vexp) at=.211
.end
