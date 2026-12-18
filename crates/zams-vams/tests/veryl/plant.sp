11-bit SAR with a weighted DAC and a 0.5 ps comparator pole
Vdd vdd 0 1
Vclk clk 0 pulse(0 1 1p 1p 1p 3p 10p)
Vrst rst 0 pulse(1 0 5p 1p 1p 500p 600p)
Vstart start 0 pulse(0 1 7p 1p 1p 10p 600p)
Rbusy busy 0 1G
Rdone done 0 1G
R0 b0 0 1G
R1 b1 0 1G
R2 b2 0 1G
R3 b3 0 1G
R4 b4 0 1G
R5 b5 0 1G
R6 b6 0 1G
R7 b7 0 1G
R8 b8 0 1G
R9 b9 0 1G
R10 b10 0 1G
Vin in 0 0.714111328125
Berror err 0 V=0.5+v(in)-(1024*v(b10)+512*v(b9)+256*v(b8)+128*v(b7)+64*v(b6)+32*v(b5)+16*v(b4)+8*v(b3)+4*v(b2)+2*v(b1)+v(b0))/2048
Rcmp err cmp 1k
Ccmp cmp 0 0.5f
.tran 0.1p 140p
.end
