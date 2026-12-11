Sky130 TT matched pair sharing a nominal geometry bin
.options temp=27 scale=1u
.include bundle/pdk_models/sky130-models/models/parameters/lod.spice
.include bundle/pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__mismatch.corner.spice
.include bundle/pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice
Vdd dd 0 1.8
Vg in 0 PWL(0 0.9 200p 1.05)
Ra dd a 2k
Rb dd b 2k
Ca a 0 20f
Cb b 0 20f
Xa a in 0 0 sky130_fd_pr__nfet_01v8 l=0.15 w=1.26
Xb b in 0 0 sky130_fd_pr__nfet_01v8 l=0.15 w=1.26
.tran 1p 200p
.end
