Vdd dd 0 1.2
.model n nmos(level=1 vto=0.35 kp=150u)
.model p pmos(level=1 vto=-0.35 kp=70u)
Vbl bl 0 pulse(1.2 0 2n 100p 100p 3n 10n)
Vbb bb 0 pulse(0 1.2 2n 100p 100p 3n 10n)
Vsel sel 0 pulse(1.2 0 4n 100p 100p 6n 10n)
Vwl wl 0 pulse(1.2 0 1n 100p 100p 9n 10n)
