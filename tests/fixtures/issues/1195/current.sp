pulse source with a resistor
V1 a 0 pulse(0 1 1n 0.1n 0.1n 5n 20n)
R1 a 0 1k
.tran 0.1n 10n
.meas tran ipk min i(v1)
.assert i(v1) 2m
.end
