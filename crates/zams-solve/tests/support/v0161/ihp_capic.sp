ihp_capic
pre_osdi osdi/psp103.osdi
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
NN0 out g 0 0 sg13g2_lv_nmos_psp w=1u l=0.13u nf=1 mult=1 as=3.3999999999999996e-13 ad=3.3999999999999996e-13 ps=2.6799999999999998e-06 pd=2.6799999999999998e-06 ngcon=2
Vg g 0 1.2
Cl out 0 100f ic=1.2
.tran 2p 500p uic
.end
