IHP SG13G2 charge-pump PLL with XOR phase detector
.include "ihp_sg13g2_lv_flat.mod"
.include "devices.inc"
.option temp=27 tnom=27 reltol=1e-5 method=trap
* Complementary transmission gates select ref or its inverse from feedback.
.subckt detector ref feedback phase supply
Xref ref refb supply inv
Xfb feedback fbb supply inv
Xn0 phase fbb ref 0 nf
Xp0 phase feedback ref supply pf
Xn1 phase feedback refb 0 nf
Xp1 phase fbb refb supply pf
.ends
.subckt detector__rtl ref feedback phase supply
Roff phase 0 1meg
.ends
.subckt detector__svrnm ref feedback phase supply
Roff phase 0 1meg
.ends

Idd 0 vdd 1.2
Rdd vdd 0 1
Rref ref 0 1
Iref 0 ref pulse(0 1.2 100p 10p 10p 270p 560p)
Xcontrol ref feedback phase vdd detector
* The active-low PMOS sources charge and the active-high NMOS sinks it.
Xpump source phase vdd vdd pf
Xdrain sink phase 0 0 nf
Rup source ctrl 8k
Rdown sink ctrl 8k
Rbias vdd ctrl 10k
Rleak ctrl 0 2k
Rzero ctrl filt 800
Cfilt filt 0 200f
Chf ctrl 0 25f
* PMOS header starves the three-stage ring as ctrl rises.
Xheader rail ctrl vdd vdd pf
Crail rail 0 10f
Ren en 0 1
Ien 0 en PWL(0 0 15p 0 20p 1.2)
Xpa x z rail rail pf
Xpb x en rail rail pf
Xna x z mid 0 nf
Xnb mid en 0 0 nf
Xy x y rail inv
Xz y z rail inv
Xiso z zb vdd inv
Xfb zb feedback vdd inv
Cx x 0 4f
Cy y 0 4f
Cz z 0 4f
.tran 2p 5600p
.end
