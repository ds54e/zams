* Inductively degenerated feedback amplifier
.param rsrc=50 rch=1200 cinval=3p ldval=15n wid=55u len=0.5u
Vin input 0 DC 0.72 AC 0.7 31
Vdd dd 0 1.8
Rs input gate {rsrc}
Rload dd out {rch}
Rfb out gate 2500
Rout out drain 220
Cin gate 0 {cinval}
Cout drain 0 0.9p
Ldeg src tail {ldval}
Rdeg tail 0 75
M1 drain gate src 0 nch W={wid} L={len}
.model nch NMOS(level=1 kp=140u vto=0.45 lambda=0.08 gamma=0.2 cox=3m cgdo=0.5n kf=7e-25 af=1.1 nlev=1)
.noise v(out) Vin lin 5 100meg 900meg
.end
