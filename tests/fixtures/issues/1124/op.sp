NMOS with drain below source
.model mn psp103va type=1
Vd d 0 -0.5
Vg g 0 0.8
Vb b 0 -0.6
M1 d g 0 b mn w=4u l=0.5u
.option savecurrents
.save all
.op
.end
