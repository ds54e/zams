coupled inductor K mismatch
Vin n1 0 DC 0 AC 1 SIN(0 1 100meg)
R1 n1 p1 50
L1 p1 0 10n
L2 out 0 10n
R2 out 0 50
K1 L1 L2 {agauss(0.8, 0.05, 1)}
.ac LIN 1 100meg 100meg
.tran 0.1n 5n
.end
