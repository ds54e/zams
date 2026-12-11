Sky130 TT common-source RF amplifier
.options temp=16.85 scale=1u
.include bundle/pdk_models/sky130-models/models/parameters/lod.spice
.include bundle/pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__mismatch.corner.spice
.include bundle/pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice
P1 in 0 dc 1.05 port=1
P2 out 0 port=2
Vdd dd 0 1.8
Ld dd drain 30n
Rd dd drain 1k
Cout drain out 150p
Xamp drain in 0 0 sky130_fd_pr__nfet_01v8 l=0.15 w=80
.sp lin 3 1G 3G
.end
