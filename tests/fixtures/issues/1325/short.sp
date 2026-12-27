* on NMOS shorts the supply net to ground
.model nch nmos level=1 vto=0.5 kp=200u
VDD vdd 0 1.8
VG g 0 1.8
M1 vdd g 0 0 nch w=100u l=1u
.tran 0.1n 10n
.end
