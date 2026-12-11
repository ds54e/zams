* The second input switches after the first to exercise internal stack nodes.
.subckt nand2 in out vp
Vb b 0 PWL(0 1.2 300p 1.2 400p 0 700p 0 800p 1.2)
Xp1 out in vp vp pf
Xp2 out b vp vp pf
Xn1 out in mid 0 nf
Xn2 mid b 0 0 nf
.ends
.subckt nor2 in out vp
Vb b 0 PWL(0 1.2 300p 1.2 400p 0 700p 0 800p 1.2)
Xp1 mid in vp vp pf
Xp2 out b mid vp pf
Xn1 out in 0 0 nf
Xn2 out b 0 0 nf
.ends
.subckt and2 in out vp
Xgate in mid vp nand2
Xinv mid out vp inv
.ends
.subckt or2 in out vp
Xgate in mid vp nor2
Xinv mid out vp inv
.ends
.subckt xor2 in out vp
Vb b 0 PWL(0 1.2 300p 1.2 400p 0 700p 0 800p 1.2)
Xia in na vp inv
Xib b nb vp inv
* b=0 passes in, b=1 passes its complement
Xn0 out nb in 0 nf
Xp0 out b in vp pf
Xn1 out b na 0 nf
Xp1 out nb na vp pf
.ends
