Synchronous boost with a 1 MHz gate drive and smooth switches
.param inductance=2.2u capacitance=1.2u esr=0.1 ron_high=0.11 load=12
Vin in 0 3
Vhigh hi 0 PULSE(0 1 80n 100n 100n 300n 1u)
Vref ref 0 1
Shi sw out ref hi high
Slo sw 0 hi 0 low
.model high sw(ron={ron_high} roff=150 vt=0.6 vh=-0.16)
.model low sw(ron=0.08 roff=150 vt=0.6 vh=-0.16)
L1 in coil {inductance}
Rdcr coil sw 0.08
Resr out cap {esr}
Cout cap 0 {capacitance}
Rload out 0 {load}
.tran 2n 21u
.end
