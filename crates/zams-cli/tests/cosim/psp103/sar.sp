Three-bit SAR, differential pair with a current mirror load and CMOS decision buffer
.include "@MODELS@"
.include "@DEVICES@"
.option temp=27 tnom=27 reltol=1e-5 vntol=1e-8 abstol=1e-14 method=trap
Idd 0 vdd 12
Rdd vdd 0 0.1
Iin 0 in PWL(0 0.80 3300p 0.80 3310p 0.95)
Rin in 0 1
Ibias 0 bias 0.68
Rbias bias 0 1
R2 b2 dac 20k
R1 b1 dac 40k
R0 b0 dac 80k
Rterm dac 0 80k
Xleft out in tail 0 nf
Xright mirror dac tail 0 nf
Xtail tail bias 0 0 nf
Xload out mirror vdd vdd pf
Xdiode mirror mirror vdd vdd pf
Xbuf out cmp vdd inv
Ccmp cmp 0 5f
.tran 1p 6650p
.end
