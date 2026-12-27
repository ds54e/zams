* switched-off NMOS pass gate
.model nm psp103va type=1
Vd d 0 1.2
Vg g 0 0 ac 1
Vs s 0 1.2
Vb b 0 0
N1 d g s b nm w=1u l=0.13u
.op
.ac dec 1 1k 1g
.end
