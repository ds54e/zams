nand
pre_osdi osdi/bsim4_ecl.osdi
.options scale=1u
.include pdk_models/sky130-models/models/parameters/lod.spice
.include pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__mismatch.corner.spice
.include pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice
.include pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__mismatch.corner.spice
.include pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__tt.corner.spice
Vdd dd 0 1.8
Vin in 0 PULSE(0 1.8 50p 10p 10p 200p 500p)
Ven en 0 PULSE(0 1.8 20p 10p 10p 700p 2n)
XPA y in dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XPB y en dd dd sky130_fd_pr__pfet_01v8 w=2 l=0.15
XNA y in x 0 sky130_fd_pr__nfet_01v8 w=2 l=0.15
XNB x en 0 0 sky130_fd_pr__nfet_01v8 w=2 l=0.15
.tran 2p 1n
.end
