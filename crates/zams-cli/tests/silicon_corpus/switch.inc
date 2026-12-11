* Pass devices and transmission-gate signal paths
.subckt n_pass in out vp
Xpass out vp in 0 nf
Rload out 0 100k
.ends
.subckt p_pass in out vp
Xpass out 0 in vp pf
Rload vp out 100k
.ends
.subckt transmission_gate in out vp
Xn out vp in 0 nf
Xp out 0 in vp pf
.ends
.subckt sample_hold in out vp
Vclk clk 0 PWL(0 1.2 320p 1.2 400p 0 750p 0 830p 1.2)
Xclk clk clkb vp inv
Xn out clk in 0 nf
Xp out clkb in vp pf
Chold out 0 40f
Rleak out 0 10meg
.ends
.subckt mux2 in out vp
Va a 0 0.25
Vb b 0 0.9
Xsel in selb vp inv
Xn0 out selb a 0 nf
Xp0 out in a vp pf
Xn1 out in b 0 nf
Xp1 out selb b vp pf
.ends
