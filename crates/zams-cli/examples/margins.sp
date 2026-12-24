Gate bias sweep on a saturated common-source stage
.model n nmos level=1 vto=0.4 kp=100u cox=0.004
.subckt stage out gate
M1 out gate 0 0 n w=3u l=1u
.ends
.param bias=0.6
.step param bias list 0.6 1.2
Vd d 0 1
Vg g 0 {bias}
Xamp d g stage
Cload d 0 5f
.end
