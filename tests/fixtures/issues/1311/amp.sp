* One transistor amplifier with input step
.model nm nmos vto=0.7 kp=100u lambda=0.02 cj=1e-3 cjsw=2e-10 cgdo=2e-10
Vdd vdd 0 3
Vin in 0 pulse(1 1.1 1n 0.5n 0.5n 1 2) ac 1
RL vdd d 10k
M1 d in 0 0 nm w=10u l=1u ad=10p as=10p pd=20u ps=20u
CL d 0 50f
.tran 0.1n 400n
.ac dec 1 1meg 1meg
.end
