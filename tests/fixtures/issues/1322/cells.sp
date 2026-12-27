* two instances of one stitched cell in separate branches
V1 in 0 dc 0 ac 1
X1 in o1 cell
RL1 o1 0 1k
E2 s 0 o1 0 1
X2 in o2 cell
RL2 o2 0 1k
E3 out s o2 0 0.1
.subckt cell a b
R1 a b 1k
.ends
.dspf_include "wire.dspf" cell=cell
.ac lin 1 1k 1k
.end
