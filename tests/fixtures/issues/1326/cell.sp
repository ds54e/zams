* source follower in a cell
V1 vdd 0 1.8
Vg g 0 1
X1 vdd g out 0 amp
RL out 0 10k
.model nch nmos level=1 vto=0.5 kp=200u
.subckt amp d g s b
M1 d g s b nch w=2u l=1u
.ends
.op
.end
