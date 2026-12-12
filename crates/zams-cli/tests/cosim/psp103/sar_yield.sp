SG13G2 three-bit SAR with input-referred offset and a four-bit trim DAC
.include "@MODELS@"
.include "@DEVICES@"
.option temp=27 tnom=27 reltol=1e-6 vntol=1e-9 abstol=1e-15 method=trap
Idd 0 vdd 12
Rdd vdd 0 0.1
* The input and SAR DAC are scaled by 1/2 into the pair's common-mode range.
Vin in 0 PWL(@INPUT@)
Voffset offset 0 0
Rin in left 1k
Roff offset left 1k
IcmL 0 left 1.1m
* Right gate has 200 uS total conductance. Trial weights sum to 100 uS
* including termination. Offset-binary trim has an input-referred 18.75 mV LSB.
R2 b2 right 20k
R1 b1 right 40k
R0 b0 right 80k
Rterm right 0 80k
Rt3 t3 right 80k
Rt2 t2 right 160k
Rt1 t1 right 320k
Rt0 t0 right 640k
RbiasR right 0 13061.224489795918
IcmR 0 right 95u
Ibias 0 bias 0.8
Rbias bias 0 1
Xleft out left tail 0 nf
Xright mirror right tail 0 nf
Xtail tail bias 0 0 nf
RloadL vdd out 10k
RloadR vdd mirror 10k
CloadL out 0 1f
CloadR mirror 0 1f
@MEASURES@
.tran 0.1p 24200p
.end
