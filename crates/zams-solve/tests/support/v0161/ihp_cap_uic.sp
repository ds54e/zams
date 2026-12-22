ihp_ring3cap_uic
pre_osdi osdi/psp103.osdi
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
Vdd dd 0 1.2
NP0 n1 n0 dd dd sg13g2_lv_pmos_psp w=1u l=0.13u nf=1 mult=1 as=3.3999999999999996e-13 ad=3.3999999999999996e-13 ps=2.6799999999999998e-06 pd=2.6799999999999998e-06 ngcon=2
NN0 n1 n0 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1 as=1.6999999999999998e-13 ad=1.6999999999999998e-13 ps=1.68e-06 pd=1.68e-06 ngcon=2
NP1 n2 n1 dd dd sg13g2_lv_pmos_psp w=1u l=0.13u nf=1 mult=1 as=3.3999999999999996e-13 ad=3.3999999999999996e-13 ps=2.6799999999999998e-06 pd=2.6799999999999998e-06 ngcon=2
NN1 n2 n1 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1 as=1.6999999999999998e-13 ad=1.6999999999999998e-13 ps=1.68e-06 pd=1.68e-06 ngcon=2
NP2 n0 n2 dd dd sg13g2_lv_pmos_psp w=1u l=0.13u nf=1 mult=1 as=3.3999999999999996e-13 ad=3.3999999999999996e-13 ps=2.6799999999999998e-06 pd=2.6799999999999998e-06 ngcon=2
NN2 n0 n2 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1 as=1.6999999999999998e-13 ad=1.6999999999999998e-13 ps=1.68e-06 pd=1.68e-06 ngcon=2
C0 n0 0 5f
C1 n1 0 5f
C2 n2 0 5f
.ic v(n0)=0 v(n1)=1.2 v(n2)=0 v(dd)=1.2
.tran 0.5p 400p uic
.end
