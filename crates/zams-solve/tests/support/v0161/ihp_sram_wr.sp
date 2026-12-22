sram_wr
pre_osdi osdi/psp103.osdi
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
Vdd dd 0 1.2
NP0 qb q dd dd sg13g2_lv_pmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
NN0 qb q 0 0 sg13g2_lv_nmos_psp w=1u l=0.13u nf=1 mult=1 as=3.3999999999999996e-13 ad=3.3999999999999996e-13 ps=2.6799999999999998e-06 pd=2.6799999999999998e-06 ngcon=2
NP1 q qb dd dd sg13g2_lv_pmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
NN1 q qb 0 0 sg13g2_lv_nmos_psp w=1u l=0.13u nf=1 mult=1 as=3.3999999999999996e-13 ad=3.3999999999999996e-13 ps=2.6799999999999998e-06 pd=2.6799999999999998e-06 ngcon=2
NA0 bl wl q 0 sg13g2_lv_nmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
NA1 blb wl qb 0 sg13g2_lv_nmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
Vwl wl 0 PULSE(0 1.2 50p 10p 10p 200p 400p)
Vbl bl 0 PULSE(0 1.2 30p 10p 10p 350p 800p)
Vbb blb 0 PULSE(1.2 0 30p 10p 10p 350p 800p)
.tran 2p 900p
.end
