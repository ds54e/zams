unshifted 1.2 V signal into a 3.3 V PMOS
VH vdh 0 exp(0 3.3 1n 1n 500n 1n)
VL vdl 0 1.2
MP1 x 0 vdl vdl p w=2u l=1u
MN1 x 0 0 0 n w=1u l=1u
MP2 y x vdh vdh p w=2u l=1u
MN2 y x 0 0 n w=1u l=1u
.model n nmos level=1 vto=0.4 kp=100u
.model p pmos level=1 vto=-0.4 kp=100u
.tran 0.1n 50n
.end
