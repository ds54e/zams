* LC matched common-source amplifier
.param rch=135 lgval=6n cinval=3.3p wid=210u len=0.25u
P2 out 0 port=2 z0=65
P1 in 0 port=1 z0=50
Vdd dd 0 1.8
Rhi dd g 12k
Rlo g 0 9k
Rd dd d {rch}
Rs b 0 9
Lg a g {lgval}
Ls s b 0.65n
Lo d x 3.8n
Ci in a {cinval}
Co x out 3p
Cg g 0 0.3p
Cd d 0 0.45p
Rf in out 520
M1 d g s 0 nch W={wid} L={len}
.model nch NMOS(level=1 kp=240u vto=0.4 lambda=0.11 gamma=0.25 cox=6m cgdo=0.17n cgso=0.35n)
.sp lin 5 1.8g 2.8g
.end
