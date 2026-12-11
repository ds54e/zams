* Common-source gain stages
.subckt resistive_load in out vp
Rd vp out 6k
Xgain out in 0 0 nf
.ends
.subckt degenerated in out vp
Rd vp out 6k
Xgain out in source 0 nf
Rs source 0 1k
.ends
.subckt diode_load in out vp
Ibias out 0 2u
Xload out out vp vp pf
Xgain out in 0 0 nf
.ends
.subckt active_load in out vp
Vbias bias 0 0.6
Xload out bias vp vp pf
Xgain out in 0 0 nf
.ends
.subckt cascode in out vp
Vbias bias 0 0.85
Rd vp out 6k
Xcas out bias mid 0 nf
Xgain mid in 0 0 nf
.ends
