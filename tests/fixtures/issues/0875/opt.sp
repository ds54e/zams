* Find the input for a target voltage
.param x=opt1(1,0,2)
.model search opt method=bisection relin=1e-4 relout=1e-4 itropt=30
V1 x 0 {x}
R1 x 0 1k
.tran 1n 3n sweep optimize=opt1 results=y model=search
.meas tran y find v(x) at=2n goal=0.8
.end
