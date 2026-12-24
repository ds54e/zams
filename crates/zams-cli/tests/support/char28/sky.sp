* sky130
pre_osdi @bundle@/osdi/bsim4_ecl.osdi
.include "@bundle@/pdk_models/sky130-models/models/parameters/lod.spice"
.include "@bundle@/pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice"
.include "@bundle@/pdk_models/sky130-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__mismatch.corner.spice"
.include "@bundle@/pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__tt.corner.spice"
.include "@bundle@/pdk_models/sky130-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__mismatch.corner.spice"
.options scale=1u
Xn x a 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
Xp x a vdd vdd sky130_fd_pr__pfet_01v8 w=2 l=0.15
cx x 0 20f
r1 vdd y 1k
r2 vdd 0 10meg
.end
