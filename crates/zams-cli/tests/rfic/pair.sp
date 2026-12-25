Differential RF pair with emitter degeneration and resistive collector loads
.param vcc=1.8 itail=4m fingers=1
Vdd rail 0 {vcc}
Vcm ref 0 0.95
P1 in ref port=1 z0=50
P2 p n port=2 z0=50
Rcp rail p 130
Rcn rail n 130
Xp p in ep 0 npn13G2 Nx={fingers} selft=0
Xn n ref en 0 npn13G2 Nx={fingers} selft=0
Rep ep tail 3
Ren en tail 3
Itail tail 0 {itail}
.end
