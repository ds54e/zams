ihp_r08
pre_osdi osdi/psp103.osdi
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
Vdd dd 0 1.2
V0 s0 0 PULSE(0 1.2 106.84p 10p 10p 195.71p 715.1p)
R0 s0 i0 1000
NP0 o0_0 i0 dd dd sg13g2_lv_pmos_psp w=8u l=0.13u nf=1 mult=1 as=2.7199999999999997e-12 ad=2.7199999999999997e-12 ps=1.668e-05 pd=1.668e-05 ngcon=2
NN0 o0_0 i0 0 0 sg13g2_lv_nmos_psp w=4u l=0.13u nf=1 mult=1 as=1.3599999999999999e-12 ad=1.3599999999999999e-12 ps=8.68e-06 pd=8.68e-06 ngcon=2
C1 o0_0 0 15.30f
NP1 o0_1 o0_0 dd dd sg13g2_lv_pmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
NN1 o0_1 o0_0 0 0 sg13g2_lv_nmos_psp w=1u l=0.13u nf=1 mult=1 as=3.3999999999999996e-13 ad=3.3999999999999996e-13 ps=2.6799999999999998e-06 pd=2.6799999999999998e-06 ngcon=2
C2 o0_1 0 13.12f
V1 s1 0 PULSE(0 1.2 89.05p 50p 50p 111.05p 743.0p)
R1 s1 i1 1000
NP2 o1_0 i1 dd dd sg13g2_lv_pmos_psp w=4u l=0.13u nf=1 mult=1 as=1.3599999999999999e-12 ad=1.3599999999999999e-12 ps=8.68e-06 pd=8.68e-06 ngcon=2
NN2 o1_0 i1 0 0 sg13g2_lv_nmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
C3 o1_0 0 14.19f
V2 s2 0 PULSE(0 1.2 118.79p 50p 50p 72.73p 736.1p)
NN3 o2_0 s0 s2 0 sg13g2_lv_nmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
C4 o2_0 0 9.26f
Cc4 o2_0 s0 0.14f
NP4 o2_1 o2_0 dd dd sg13g2_lv_pmos_psp w=4u l=0.13u nf=1 mult=1 as=1.3599999999999999e-12 ad=1.3599999999999999e-12 ps=8.68e-06 pd=8.68e-06 ngcon=2
NP4b o2_1 s0 dd dd sg13g2_lv_pmos_psp w=4u l=0.13u nf=1 mult=1 as=1.3599999999999999e-12 ad=1.3599999999999999e-12 ps=8.68e-06 pd=8.68e-06 ngcon=2
NN4 o2_1 o2_0 x4 0 sg13g2_lv_nmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
NN4b x4 s0 0 0 sg13g2_lv_nmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
NP5 o2_2 o2_1 dd dd sg13g2_lv_pmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
NN5 o2_2 o2_1 0 0 sg13g2_lv_nmos_psp w=1u l=0.13u nf=1 mult=1 as=3.3999999999999996e-13 ad=3.3999999999999996e-13 ps=2.6799999999999998e-06 pd=2.6799999999999998e-06 ngcon=2
.tran 1p 700p
.end
