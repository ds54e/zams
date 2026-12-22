ihp_zeroic
pre_osdi osdi/psp103.osdi
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
Vdd dd 0 1.2
NP0 out in dd dd sg13g2_lv_pmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
NN0 out in 0 0 sg13g2_lv_nmos_psp w=1u l=0.13u nf=1 mult=1 as=3.3999999999999996e-13 ad=3.3999999999999996e-13 ps=2.6799999999999998e-06 pd=2.6799999999999998e-06 ngcon=2
Vin in 0 0
Cl out 0 5f
.ic v(out)=0
.tran 2p 500p uic
.end
