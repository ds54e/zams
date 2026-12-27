* loop with DC gain 0.1
.param g=0.1
Vp fb in 0
R0 in 0 1meg
E1 x 0 0 in {g}
R1 x fb 1k
C1 fb 0 1n
.stb Vp dec 10 1 1g
.end
