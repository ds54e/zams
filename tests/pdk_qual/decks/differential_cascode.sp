Differential NMOS cascode with mirrored tail current and tracking gate bias
.model nch nmos level=1 vto=0.4 kp=200u lambda=0.02
Vdd rail 0 2.5
* The diode stack sets the mirror and common-gate cascode voltages.
Iref rail cas PWL(0 50u 5n 50u 6n 75u 12n 75u)
Mbias bias bias 0 0 nch w=10u l=1u
Mref cas cas bias 0 nch w=5u l=1u
Mtail tail bias 0 0 nch w=20u l=1u
Vp plus 0 PWL(0 1 2n 1.05 4n 0.95 8n 0.95 10n 1.05 12n 1)
Vm minus 0 PWL(0 1 2n 0.95 4n 1.05 8n 1.05 10n 0.95 12n 1)
Mp xp plus tail 0 nch w=10u l=1u
Mm xm minus tail 0 nch w=10u l=1u
Mcp dp cas xp 0 nch w=10u l=1u
Mcm dm cas xm 0 nch w=10u l=1u
Rp rail dp 10k
Rm rail dm 10k
Cp dp 0 50f
Cm dm 0 50f
.tran 200p 12n 0 10p
.end
