Three-bit successive-approximation ADC with a weighted DAC
Vdd vdd 0 1
Vin in 0 0.68
R0 b0 0 1G
R1 b1 0 1G
R2 b2 0 1G
Bcompare diff 0 V=0.5+v(in)-(4*v(b2)+2*v(b1)+v(b0))/8
Rcmp diff cmp 1k
Ccmp cmp 0 2f
.tran 0.1p 48p
.end
