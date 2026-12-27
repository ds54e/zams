PMOS pass LDO with linear voltage feedback, capacitor ESR and load pulses
.param width=1m gain=150u esr=0.05 capacitance=0.47u load=60
Vin in 0 1.8
Vref ref 0 1.4
Egate gate 0 out ref 5
Mpass out gate in in pch w={width} l=1u
.model pch pmos(level=1 vto=-0.38 kp={gain} lambda=0.05)
Rload out 0 {load}
Iextra out 0 PULSE(0 10m 300n 40n 40n 800n 2u)
Resr out cap {esr}
Cout cap 0 {capacitance}
.tran 5n 6u
.end
