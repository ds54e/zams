SKY130 11-bit SAR ADC track/hold
pre_osdi "@OSDI@/bsim4_ecl.osdi"

* The HD flip-flop uses the narrow spelling for its 0.36 um NMOS.
.subckt sky130_fd_pr__special_nfet_01v8 d g s b w=0.36 l=0.15
Xn d g s b sky130_fd_pr__nfet_01v8 w={w} l={l}
.ends
.include "@PDK@/models/parameters/lod.spice"
.include "@PDK@/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice"
.include "@PDK@/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__mismatch.corner.spice"
.include "@PDK@/cells/nfet_01v8_lvt/sky130_fd_pr__nfet_01v8_lvt__tt.corner.spice"
.include "@PDK@/cells/nfet_01v8_lvt/sky130_fd_pr__nfet_01v8_lvt__mismatch.corner.spice"
.include "@PDK@/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__tt.corner.spice"
.include "@PDK@/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__mismatch.corner.spice"
.include "@PDK@/cells/pfet_01v8_hvt/sky130_fd_pr__pfet_01v8_hvt__tt.corner.spice"
.include "@PDK@/cells/pfet_01v8_hvt/sky130_fd_pr__pfet_01v8_hvt__mismatch.corner.spice"

* TT M3/via parameters for the PDK MIM model and nominal poly for conb.
* The full RC corner pulls in an unsupported Monte Carlo resistor card.
.param tol_m3=0 rm3=0.047 rcvia3=3.41
.param m3_dw=-0.025u tc1rm3=3.424e-3 tc2rm3=-7.739e-7 tc1rvia3=2.366e-3 tc2rvia3=-1.025e-5
.subckt sky130_fd_pr__res_generic_po p n w=1 l=1
Rpoly p n {48.2*l/(w-0.056)}
.ends
.include "@PDK@/models/parameters/typical.spice"
.include "@PDK@/models/r+c/res_typical__cap_typical__lin.spice"
.include "@PDK@/cells/cap_mim_m3/sky130_fd_pr__cap_mim_m3_1.model.spice"

* Use 0.3 um source/drain extensions and 0.1 fF local wiring per terminal.
* The local subcircuits inside adc_fixture add the wire capacitances needed
* for a well-defined charge projection when a mixed-signal driver switches.
* Their outer helpers resolve the original TT cells in the global scope.
.subckt loaded_nfet_01v8 d g s b w=1 l=1
Xm d g s b sky130_fd_pr__nfet_01v8 w={w} l={l} ad={w*0.3} as={w*0.3} pd={2*w+0.6} ps={2*w+0.6}
.ends
.subckt loaded_pfet_01v8 d g s b w=1 l=1
Xm d g s b sky130_fd_pr__pfet_01v8 w={w} l={l} ad={w*0.3} as={w*0.3} pd={2*w+0.6} ps={2*w+0.6}
.ends
.subckt loaded_nfet_01v8_lvt d g s b w=1 l=1
Xm d g s b sky130_fd_pr__nfet_01v8_lvt w={w} l={l} ad={w*0.3} as={w*0.3} pd={2*w+0.6} ps={2*w+0.6}
.ends
.subckt loaded_pfet_01v8_hvt d g s b w=1 l=1
Xm d g s b sky130_fd_pr__pfet_01v8_hvt w={w} l={l} ad={w*0.3} as={w*0.3} pd={2*w+0.6} ps={2*w+0.6}
.ends

.subckt adc_fixture vinp vinn clk d10 d9 d8 d7 d6 d5 d4 d3 d2 d1 d0 dv vdda vddd vss vrefp vrefn
.subckt sky130_fd_pr__nfet_01v8 d g s b w=1 l=1
Cd d 0 0.1f
Cs s 0 0.1f
Cg g 0 0.1f
Xm d g s b loaded_nfet_01v8 w={w} l={l}
.ends
.subckt sky130_fd_pr__pfet_01v8 d g s b w=1 l=1
Cd d 0 0.1f
Cs s 0 0.1f
Cg g 0 0.1f
Xm d g s b loaded_pfet_01v8 w={w} l={l}
.ends
.subckt sky130_fd_pr__nfet_01v8_lvt d g s b w=1 l=1
Cd d 0 0.1f
Cs s 0 0.1f
Cg g 0 0.1f
Xm d g s b loaded_nfet_01v8_lvt w={w} l={l}
.ends
.subckt sky130_fd_pr__pfet_01v8_hvt d g s b w=1 l=1
Cd d 0 0.1f
Cs s 0 0.1f
Cg g 0 0.1f
Xm d g s b loaded_pfet_01v8_hvt w={w} l={l}
.ends

.include "@SAR@/scripts/layout/logic/sar_logic_core_ref.spice"
.include "@SAR@/schematic/sar_adc.spice"
.include "@SAR@/schematic/sar_logic.spice"
.include "@SAR@/schematic/cdac.spice"
.include "@SAR@/schematic/comparator.spice"

* Only the selected adapter exposes an internal drive node.
.subckt reset_driver__rtl track_b reset_gate vdda vss
Rg drive reset_gate 5
Rleak reset_gate vss 1g
Cg reset_gate vss 5f
.ends
.subckt reset_driver__svrnm track_b reset_gate vdda vss
Rg drive reset_gate 5
Rleak reset_gate vss 1g
Cg reset_gate vss 5f
.ends
Xadc vinp vinn clk d10 d9 d8 d7 d6 d5 d4 d3 d2 d1 d0 dv vdda vddd vss vrefp vrefn sar_adc
.ends

* Ramp the supplies from zero before releasing track.
.options scale=1e-6
Vdd src_vdd 0 PWL(0 0 100p 1.8)
Rdd src_vdd vdd 0.1
Cdd vdd 0 20f
Vinp src_vinp 0 PWL(0 0 100p 1.2)
Rinp src_vinp vinp 0.1
Cinp vinp 0 20f
Vinn src_vinn 0 PWL(0 0 100p 0.6)
Rinn src_vinn vinn 0.1
Cinn vinn 0 20f
Vclk src_clk 0 PWL(0 0 100p 1.8 300p 1.8 350p 0)
Rclk src_clk clk 0.1
Cclk clk 0 20f
Xdut vinp vinn clk d10 d9 d8 d7 d6 d5 d4 d3 d2 d1 d0 dv vdd vdd 0 vdd 0 adc_fixture
.tran 10p 650p
.end
