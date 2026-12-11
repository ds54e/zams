SG13G2 common-source RF amplifier at typical process
.lib bundle/pdk_models/ihp-sg13g2-models/models/cornerMOSlv.lib mos_tt
.options temp=16.85
P1 in 0 dc 0.8 port=1
P2 out 0 port=2
Vdd dd 0 1.2
Ld dd drain 30n
Rd dd drain 1k
Cout drain out 150p
Xamp drain in 0 0 sg13_lv_nmos w=100u l=130n ng=8
.sp lin 3 1G 3G
.end
