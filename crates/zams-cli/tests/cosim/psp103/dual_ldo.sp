IHP SG13G2 dual LDO with a switched main load
.include "ihp_sg13g2_lv_flat.mod"
.include "devices.inc"
.option temp=27 tnom=27 reltol=1e-5 method=trap
* NMOS differential pair, PMOS mirror and high-side pass transistor.
* When out falls below ref the right leg pulls gate down, increasing pass current.
.subckt regulator ref out supply
Xsense mirror out tail 0 nf
Xref gate ref tail 0 nf
Rtail tail 0 8k
Xdiode mirror mirror supply supply pf
Xmirror gate mirror supply supply pf
Xpass out gate supply supply pf
Ccomp gate out 15f
Cout out 0 100f
Rbleed out 0 25k
.ends

.subckt driver request load supply
Xfirst request mid supply inv
Xsecond mid load supply inv
.ends
.subckt driver__rtl request load supply
Roff load 0 1meg
.ends
.subckt driver__svrnm request load supply
Roff load 0 1meg
.ends

Idd 0 vdd 1.2
Rdd vdd 0 1
Imain 0 refa 0.90
Rmain refa 0 1
Iaux 0 refb 0.80
Raux refb 0 1
Xmain refa main vdd regulator
Xaux refb aux vdd regulator
Rrequest request 0 1
Irequest 0 request pulse(0 1.2 100p 30p 30p 250p 600p)
Xcontrol request load vdd driver
Rload main drain 8k
Xload drain load 0 0 nf
.tran 2p 1200p
.end
