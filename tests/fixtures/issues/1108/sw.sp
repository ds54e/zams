self-heating resistor, and a switch that only loads the supply
Vd vdd 0 2
R1 vdd out 1k
N1 out 0 m
.model m rth
S1 vdd x c 0 sm
R9 x 0 10k
Vc c 0 PULSE(0 1 50n 1n 1n 500n 1u)
.model sm sw ron=1 roff=1g vt=0.5 vh=0
.tran 1n 200n
.end
