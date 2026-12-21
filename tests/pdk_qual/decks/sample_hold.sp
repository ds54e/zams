Switched-capacitor sample and hold with finite acquisition time and droop
.model gate sw(ron=100 roff=1e12 vt=0.9 vh=0.1)
Vin in 0 PWL(0 0.3 9n 0.3 10n 1.5 19n 1.5 20n 0.6 29n 0.6 30n 1.2)
Vclk clk 0 PULSE(0 1.8 1n 200p 200p 6n 10n)
Rsrc in src 400
Strack src hold clk 0 gate
Chold hold 0 2p
Rleak hold 0 100k
.tran 500p 40n 0 10p
.end
