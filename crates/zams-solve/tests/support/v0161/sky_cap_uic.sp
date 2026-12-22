sky_ring3cap_uic
pre_osdi osdi/bsim4_ecl.osdi
.options scale=1u
.include pdk_models/sky130-models/models/parameters/lod.spice
.include pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__mismatch.corner.spice
.include pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice
.include pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__mismatch.corner.spice
.include pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__tt.corner.spice
Vdd dd 0 1.8
XP0 n1 n0 dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XN0 n1 n0 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
XP1 n2 n1 dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XN1 n2 n1 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
XP2 n0 n2 dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XN2 n0 n2 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
C0 n0 0 5f
C1 n1 0 5f
C2 n2 0 5f
.ic v(n0)=0 v(n1)=1.8 v(n2)=0 v(dd)=1.8
.tran 0.5p 400p uic
.end
