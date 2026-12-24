* Locked charge pump with overlapping switch pulses and fixed output bias
.include sky130.inc
Vdd vdd 0 1.8
Vup upb 0 pulse(1.8 0 1n 20p 20p 200p 10n)
Vdown down 0 pulse(0 1.8 1n 20p 20p 200p 10n)
Xup src upb vdd vdd pf
Xdown sink down 0 0 nf
Rup src ctrl 4k
Rdown ctrl sink 4k
Vbias bias 0 .9
Vsense ctrl bias 0
.tran 10p 40n
.end
