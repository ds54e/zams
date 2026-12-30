common-emitter amplifier with 0.3 nH emitter lead
P1 in 0 port=1 z0=50
P2 out 0 port=2 z0=75
Cin in b 1n
Lb b vb 1u
Vb vb 0 0.8
Vcc vcc 0 3
Lc vcc c 200n
Co c out 1n
Q1 c b e qm m=4
Le e 0 0.3n
.model qm npn is=1e-16 bf=100 rb=20 re=1 rc=5 cje=0.5p cjc=0.1p tf=5p vaf=40
.end
