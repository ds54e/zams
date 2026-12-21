Low-dropout regulator with a PMOS pass device and a pulsed current load
.model pch pmos level=1 vto=-0.45 kp=100u lambda=0.02
Vdd rail 0 1.8
Vref ref 0 0.75
Rtop out fb 50k
Rbot fb 0 50k
Bamp drive 0 V=0.9+0.65*tanh(60*(V(fb)-V(ref)))
Rdrive drive gate 2k
Cgate gate 0 10p
Mpass out gate rail rail pch w=1000u l=1u
Cout out 0 10n
Iload out 0 PULSE(500u 4.5m 200n 40n 40n 760n 2u)
.tran 20n 2u 0 1n
.end
