* BSIM4 noise
vd d 0 1.2
vg g 0 1 ac 1
m1 d g 0 0 dut w=10u l=0.18u
.model dut nmos level=54 version=4.83 vth0=0.55 k1=0.53 k2=-0.0186 tnoimod=2 fnoimod=0 kf=0
.tran 5n 20n
.end
