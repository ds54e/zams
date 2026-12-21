Diode voltage doubler with a clocked flying capacitor
.model rect d(is=1e-12 n=1 rs=5)
Vdd rail 0 1.8
Vclk clk 0 PULSE(0 1.8 1n 1n 1n 4n 12n)
Dpre rail fly rect
Dboost fly out rect
Cfly fly clk 2p
Cstore out 0 4p
Rload out 0 100k
.tran 1n 60n 0 50p
.end
