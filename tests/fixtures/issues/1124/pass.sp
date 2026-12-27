NMOS pass transistor charging and discharging a capacitor
.model mn psp103va type=1
Vin in 0 PULSE(0 0.6 1n 0.1n 0.1n 20n 40n)
Vg g 0 1.5
Vb b 0 0
M1 in g out b mn w=2u l=0.3u
C1 out 0 1p
.option savecurrents
.save all
.tran 0.1n 40n
.end
