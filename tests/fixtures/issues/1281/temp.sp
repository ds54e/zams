common-source stage with one hot device
.param dv=agauss(0,2m,1)
.model nch nmos level=14 version=4.8 vth0=0.4
Vdd vdd 0 1.2
Vg g 0 0.6
Rd vdd out 5k
M1 out g 0 0 nch W=1u L=0.1u temp=60 delvto={dv}
.op
.end
