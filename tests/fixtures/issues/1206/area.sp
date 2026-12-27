* NPN with four unit emitters
.param a=2
Vc c1 0 2
Rl c1 c 10
Vb b1 0 dc 0.8 ac 1
Rb b1 b 1k
Q1 c b 0 0 vm area=4
.model vm npn level=9 is=1e-17 ibei=1e-19 iben=0 ikf=50m vef=50 rcx=1 rbx=1 rbi=1 re=0.1
.noise v(c) Vb lin 1 1k 1k
.end
