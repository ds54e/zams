Two length bins with different mobility
.param l=1u w=1u
.model nm.1 nmos level=54 vth0=0.40 toxe=2n rdsmod=1 rdsw=200 u0=0.05 lmin=0.1u lmax=1u wmin=0.1u wmax=10u
.model nm.2 nmos level=54 vth0=0.40 toxe=2n rdsmod=1 rdsw=200 u0=0.025 lmin=1u lmax=10u wmin=0.1u wmax=10u
Vd d 0 1
Vg g 0 0.8
M1 d g 0 0 nm l={l} w={w}
.op
.end
