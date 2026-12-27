Three-stage transconductance feedback amplifier
.param dominant=10n load=100p
Vloop out ret 0
Rtop ret fb 5k
Rbottom fb 0 20k
Rfeed out fb 100k
G1 a 0 fb 0 20m
R1 a 0 10k
C1 a 0 {dominant}
G2 b 0 0 a 1m
R2 b 0 1k
C2 b 0 400p
G3 out 0 0 b 1m
R3 out 0 1k
C3 out 0 {load}
.stb Vloop dec 40 100 10meg
.end
