* Parallel noisy resistors
I1 0 o dc 1u ac 1
.model rm vres
N1 o 0 rm m=3
.noise v(o) I1 lin 1 1k 1k
.end
