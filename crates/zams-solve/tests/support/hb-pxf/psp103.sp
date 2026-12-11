SG13G2 TT common-source periodically pumped mixer
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
.option temp=27 reltol=1e-9 abstol=1e-15 vntol=1e-11
Vdd rail 0 1.2
Vlo lo 0 SIN(0.55 0.1 16meg)
Vprobe gate lo DC 0
Rd rail out 3k
Co out 0 2p
N1 out gate 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2
