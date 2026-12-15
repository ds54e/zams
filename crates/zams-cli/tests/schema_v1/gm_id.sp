Mirrored BSIM4 biases with a below-abstol point between two conducting points
.option abstol=1e-9
.model ndev nmos level=54 vth0=0.6 k1=0.53 k2=-0.0186
.model pdev pmos level=54 vth0=-0.6 k1=0.53 k2=-0.0186
Vg gn 0 1
Eg gp 0 gn 0 -1
Vdn dn 0 0.8
Vdp dp 0 -0.8
Mp dp gp 0 0 pdev w=4u l=0.5u
Mn dn gn 0 0 ndev w=4u l=0.5u
.dc Vg list 1 0 0.75
.end
