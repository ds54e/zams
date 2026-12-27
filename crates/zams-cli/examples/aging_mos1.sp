PMOS amplifier with source degeneration and a weak NMOS current sink
.param width=4u length=0.5u copies=1.2 threshold=-0.38 gain=150u bias=0.42
Vdd rail 0 1.5
Vgate gate 0 DC {bias}
Vbias b 0 0.76
Rsource rail src 190
Rload out 0 1.6k
Mtop out gate src src pch w={width} l={length} m={copies}
Mbot out b 0 0 nch w=1u l=1u
.model pch pmos(level=1 vto={threshold} kp={gain} lambda=0.05)
.model nch nmos(level=1 vto=0.36 kp=125u lambda=0.06)
.op
.end
