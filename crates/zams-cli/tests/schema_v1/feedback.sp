One-pole feedback loop without a finite gain margin
.param gain=agauss(2,0.01,1)
Vloop p n 0
G1 p 0 n 0 {gain}
R1 p 0 1
C1 p 0 1
.stb Vloop dec 10 0.01 10
.end
