* Educational MOS1 process corners. Slow devices have a higher absolute threshold.
.lib ss
.model dn nmos level=1 vto=0.43 kp=250u is=1e-22
.model up pmos level=1 vto=-0.43 kp=250u is=1e-22
.endl ss
.lib tt
.model dn nmos level=1 vto=0.40 kp=350u is=1e-22
.model up pmos level=1 vto=-0.40 kp=350u is=1e-22
.endl tt
.lib ff
.model dn nmos level=1 vto=0.40 kp=475u is=1e-22
.model up pmos level=1 vto=-0.40 kp=475u is=1e-22
.endl ff
