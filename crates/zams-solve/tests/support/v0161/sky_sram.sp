sky_sram
pre_osdi osdi/bsim4_ecl.osdi
.options scale=1u
.include pdk_models/sky130-models/models/parameters/lod.spice
.include pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__mismatch.corner.spice
.include pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice
.include pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__mismatch.corner.spice
.include pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__tt.corner.spice
Vdd dd 0 1.8
XP0 qb q dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XN0 qb q 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
XP1 q qb dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XN1 q qb 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
.ic v(q)=1.8 v(qb)=0 v(dd)=1.8
.tran 2p 500p uic
.end
