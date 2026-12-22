ihp_sw2
pre_osdi osdi/psp103.osdi
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
Vdd dd 0 1.2
Vin in 0 PULSE(0 1.2 50p 10p 10p 200p 500p)
Ven en 0 PULSE(0 1.2 20p 10p 10p 700p 2n)
NPA y in dd dd sg13g2_lv_pmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
NPB y en dd dd sg13g2_lv_pmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
NNA y in x 0 sg13g2_lv_nmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
NNB x en 0 0 sg13g2_lv_nmos_psp w=2u l=0.13u nf=1 mult=1 as=6.799999999999999e-13 ad=6.799999999999999e-13 ps=4.68e-06 pd=4.68e-06 ngcon=2
Vc ctl 0 PULSE(0 1 110.5p 20p 20p 100p 260p)
S1 y h ctl 0 smod
Ch h 0 5f
Rh h 0 1meg
.model smod SW(RON=100 ROFF=1e9 VT=0.5 VH=0.1)
.tran 2p 800p
.end
