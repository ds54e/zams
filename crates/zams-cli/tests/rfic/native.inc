* Offline pin-compatible SG13G2 test double. Illustrative native BJT,
* without foundry parameters, substrate coupling or self-heating.
.param beta=130
.subckt npn13G2 c b e s Nx=1 selft=0
Qcore c b e fast {Nx}
.model fast npn is=1e-16 bf={beta} vaf=60 cje=65f cjc=25f tf=2p rb=6 rc=2
.ends npn13G2
