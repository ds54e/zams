SG13G2 TT common-source stage with drain feed and mismatched input
.lib "bundle/pdk_models/ihp-sg13g2-models/models/cornerMOSlv.lib" mos_tt
.options temp=27 parhier=local reltol=1e-9 abstol=1e-15 vntol=1e-10
Vdd rail 0 1.2
Rd rail drain 100
Vbias bias 0 0.6
Rin gate bias 175
Xamp drain gate 0 0 sg13_lv_nmos w=175u l=130n ng=35
P1 gate 0 port=1 dc=0.6
P2 drain 0 port=2
.end
