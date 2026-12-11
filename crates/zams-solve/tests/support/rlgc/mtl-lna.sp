SG13G2 common-source LNA with a coupled feed and terminated neighbor
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
.options temp=16.85 reltol=1e-8 abstol=1e-15 vntol=1e-10
Vdd dd 0 1.2
Ld dd drain 30n
Rd dd drain 1k
Cout drain out 150p
Namp drain gate 0 0 sg13g2_lv_nmos_psp w=100u l=130n nf=8 mult=1 as=22.75p ad=19p ps=128.64u pd=103.04u ngcon=2
Ra aux 0 62
Rb quiet 0 75
Ofeed (in 0 aux 0 gate 0 quiet 0) feed
.model feed MTL(len=0.012 r11=15 r22=24 l11=280n l12=65n l22=370n c11=110p c12=-14p c22=83p g11=0.001 g22=0.002 flo=100meg fhi=20G dc11=62p dc12=-12p dc22=42p)
