SG13G2 SSTL-2 DQ pad
pre_osdi "@OSDI@/psp103.osdi"
pre_osdi "@OSDI@/r3_cmc.osdi"
.lib "@TIER3@/pdks/ihp-sg13g2-local/models/cornerMOSlv.lib" mos_tt
.lib "@TIER3@/pdks/ihp-sg13g2-local/models/cornerMOShv.lib" mos_tt
.lib "@TIER3@/pdks/ihp-sg13g2-local/models/cornerRES.lib" res_typ
.include "@TIER3@/bundles/v050-b03/esd.inc"
.include "@TIER3@/snapshots/ddr-phy/sch/pads/ihp130/sstl2_dq.spice"

* Replace the TX data shifter only. OE retains its transistor-level shifter.
.subckt ihp_sstl2_up__rtl A Y YB VDD VSS VDDIO VSSIO
Rh drive_h Y 5
Rl drive_l YB 5
Ry Y VSSIO 1g
Ryb YB VSSIO 1g
.ends
.subckt ihp_sstl2_up__svrnm A Y YB VDD VSS VDDIO VSSIO
Rh drive_h Y 5
Rl drive_l YB 5
Ry Y VSSIO 1g
Ryb YB VSSIO 1g
.ends

* Small source impedances keep ideal voltage sources off the MOS terminals.
Vcore src_vdd 0 1.2
Rcore src_vdd vdd 0.1
Vio src_vddq 0 2.5
Rio src_vddq vddq 0.1
Vref src_vref 0 1.25
Rref src_vref vref 0.1
Vdata src_din 0 PULSE(0 1.2 200p 100p 100p 2n 4n)
Rdata src_din din 0.1
Xdut din vdd rx dq vref vddq vdd 0 vddq 0 ihp130_sstl2_dq
Rterm dq vref 50
Cload dq 0 2p
Crx rx 0 50f
.tran 10p 4n
.end
