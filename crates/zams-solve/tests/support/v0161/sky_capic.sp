sky_capic
pre_osdi osdi/bsim4_ecl.osdi
.options scale=1u
.include pdk_models/sky130-models/models/parameters/lod.spice
.include pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__mismatch.corner.spice
.include pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice
.include pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__mismatch.corner.spice
.include pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__tt.corner.spice
XN0 out g 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
Vg g 0 1.8
Cl out 0 100f ic=1.8
.tran 2p 500p uic
.end
