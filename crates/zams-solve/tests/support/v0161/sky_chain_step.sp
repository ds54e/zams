chain_step
pre_osdi osdi/bsim4_ecl.osdi
.options scale=1u
.include pdk_models/sky130-models/models/parameters/lod.spice
.include pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__mismatch.corner.spice
.include pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice
.include pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__mismatch.corner.spice
.include pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__tt.corner.spice
Vdd dd 0 1.8
Vin in 0 PULSE(0 1.8 50p 0 0 200p 500p)
XP1 a1 in dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XN1 a1 in 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
XP2 a2 a1 dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XN2 a2 a1 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
XP3 a3 a2 dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XN3 a3 a2 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
XP4 a4 a3 dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XN4 a4 a3 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
XP5 a5 a4 dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XN5 a5 a4 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
.tran 2p 600p
.end
