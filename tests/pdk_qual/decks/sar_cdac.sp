Three-bit SAR slice with a charge redistribution DAC and clocked comparator
* Trial codes 100, 110, 101 for a 1.1 V input and a 1.6 V full scale.
Vmsb b2 0 PWL(0 0 1n 0 2n 1.6)
Vmid b1 0 PWL(0 0 11n 0 12n 1.6 21n 1.6 22n 0)
Vlsb b0 0 PWL(0 0 21n 0 22n 1.6)
C2 dac b2 4p
C1 dac b1 2p
C0 dac b0 1p
Cdummy dac 0 1p
Rleak dac 0 100meg
Vin in 0 1.1
Vclk clk 0 PULSE(0 1.8 4n 500p 500p 3n 10n)
Bcmp raw 0 V=0.5*V(clk)*(1+tanh(80*(V(in)-V(dac))))
Rout raw bit 1k
Cout bit 0 200f
.tran 500p 30n 0 20p
.end
