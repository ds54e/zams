behavioral comparator with a load capacitor
V1 a 0 PULSE(0 1 10n 10n 10n 40n 100n)
B1 o 0 V={v(a)>0.9?1:0}
C1 o 0 10p
.tran 1n 200n
.meas tran x INTEG v(o) FROM=0 TO=100n
.end
