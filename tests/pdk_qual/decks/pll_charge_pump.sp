PLL charge pump with a second-order passive loop filter
* Equal source and sink currents with unequal UP and DOWN pulse widths.
Iup 0 ctrl PULSE(0 50u 5n 1n 1n 19n 100n)
Idown ctrl 0 PULSE(0 50u 55n 1n 1n 9n 100n)
Vbias bias 0 0.9
Rleak bias ctrl 10meg
Cripple ctrl 0 5p
Rzero ctrl store 2k
Cstore store 0 45p
.tran 2n 200n 0 100p
.end
