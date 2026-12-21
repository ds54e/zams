Five-transistor OTA with PMOS mirror and capacitive output
.model nch nmos level=1 vto=0.4 kp=200u lambda=0.05
.model pch pmos level=1 vto=-0.4 kp=100u lambda=0.05
Vdd rail 0 1.8
Vbias bias 0 0.7
Vref ref 0 1
Vin in 0 PWL(0 1 1n 1 2n 1.02 5n 1.02 6n 0.98 9n 0.98 10n 1)
Mtail tail bias 0 0 nch w=10u l=1u
M1 mirror in tail 0 nch w=5u l=1u
M2 out ref tail 0 nch w=5u l=1u
M3 mirror mirror rail rail pch w=10u l=1u
M4 out mirror rail rail pch w=10u l=1u
Cload out 0 100f
.tran 250p 12n 0 25p
.end
