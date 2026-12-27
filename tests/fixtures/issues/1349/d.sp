data sensed near a sampling edge
.param rr=1k
Vdd vdd 0 1
Vs s 0 SIN(0.5 0.5 200meg)
R1 s d {rr}
C1 d 0 1p
Rc ck 0 1k
.step param rr list 1k 0.98k
.options reltol=1e-2
.tran 50p 6n
.end
