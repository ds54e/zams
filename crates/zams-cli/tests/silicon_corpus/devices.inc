* SG13G2 LV unit devices. Terminal order is drain, gate, source, bulk.
.subckt nf d g s b
Nmos d g s b sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1 as=0.17p ad=0.17p ps=1.68u pd=1.68u
.ends
.subckt pf d g s b
Nmos d g s b sg13g2_lv_pmos_psp w=1u l=0.13u nf=1 mult=1 as=0.34p ad=0.34p ps=2.68u pd=2.68u
.ends
.subckt inv a y vp
Xp y a vp vp pf
Xn y a 0 0 nf
.ends
