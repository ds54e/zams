* source follower
V1 vdd 0 1.8
Vg g 0 1
M1 vdd g out 0 nch w=2u l=1u
RL out 0 10k
.model nch nmos level=1 vto=0.5 kp=200u
.op
.end
