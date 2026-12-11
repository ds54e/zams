* Differential input stages, single-ended observation
.subckt resistive_tail in out vp
Vref ref 0 0.65
Rd vp out 5k
Rr vp right 5k
Xl out in tail 0 nf
Xr right ref tail 0 nf
Rt tail 0 3k
.ends
.subckt current_tail in out vp
Vref ref 0 0.65
Vbias bias 0 0.68
Rd vp out 5k
Rr vp right 5k
Xl out in tail 0 nf
Xr right ref tail 0 nf
Xt tail bias 0 0 nf
.ends
.subckt mirror_load in out vp
Vref ref 0 0.65
Vbias bias 0 0.52
Xpl out right vp vp pf
Xpr right right vp vp pf
Xl out in tail 0 nf
Xr right ref tail 0 nf
Xt tail bias 0 0 nf
.ends
.subckt source_degenerated in out vp
Vref ref 0 0.65
Rd vp out 5k
Rr vp right 5k
Xl out in sl 0 nf
Xr right ref sr 0 nf
Rl sl tail 1k
Rrg sr tail 1k
Rt tail 0 3k
.ends
.subckt p_input in out vp
Vref ref 0 0.55
Rd out 0 5k
Rr right 0 5k
Xl out in tail vp pf
Xr right ref tail vp pf
Rt vp tail 3k
.ends
