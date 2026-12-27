two coupled bond wires
V1 s 0 1
L1 s vdd 0.1n
L2 s vdd2 0.2n
K1 L1 L2 0.5
Cd load 0 20p
I1 load 0 pulse(1m 100m 1n 0.1n 0.1n 1n 4n)
.tran 10p 10n
.end
