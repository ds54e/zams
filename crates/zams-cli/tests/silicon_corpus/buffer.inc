* CMOS output drivers
.subckt inverter in out vp
Xdriver in out vp inv
.ends
.subckt two_stage in out vp
Xfirst in mid vp inv
Xlast mid out vp inv
.ends
.subckt tapered in out vp
Xfirst in mid vp inv
Xlast1 mid out vp inv
Xlast2 mid out vp inv
.ends
.subckt current_starved in out vp
Vbp bp 0 0.6
Vbn bn 0 0.6
Xphead high bp vp vp pf
Xp out in high vp pf
Xn out in low 0 nf
Xnfoot low bn 0 0 nf
.ends
.subckt tristate in out vp
Ven en 0 PWL(0 1.2 400p 1.2 480p 0 700p 0 780p 1.2)
Xenable en enb vp inv
Xphead high enb vp vp pf
Xp out in high vp pf
Xn out in low 0 nf
Xnfoot low en 0 0 nf
Rpull vp out 8k
.ends
