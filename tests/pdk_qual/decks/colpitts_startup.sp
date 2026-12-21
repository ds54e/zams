Common-gate Colpitts oscillator with a single startup pulse
.model nch nmos level=1 vto=0.4 kp=200u lambda=0.02
Vdd rail 0 1.8
Vgate gate 0 1.2
Mosc tank gate tap 0 nch w=75u l=1u
Ibias tap 0 300u
Ltank rail tank 100n
Rloss rail tank 4k
Cupper tank tap 20p
Clower tap 0 20p
Ikick 0 tank PWL(0 0 100p 0 200p 200u 600p 200u 700p 0)
.tran 500p 100n 0 10p
.end
