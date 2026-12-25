SG13G2 common-emitter amplifier with a collector supply and base bias
.param fingers=4
Vdd rail 0 1.8
P1 b 0 port=1 z0=50 dc=0.82
P2 c rail port=2 z0=50
Rc rail c 125
Re e 0 5
Xpa c b e 0 npn13G2 Nx={fingers} selft=0
.end
