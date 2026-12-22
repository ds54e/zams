vbic4
pre_osdi osdi/vbic_1p3.osdi
.model dut vbic13_4t rcx=20 rci=20 rbx=20 rbi=20 re=5 cje=5f cjc=3f tf=1p
Vcc vc 0 1.5
Rl vc c 1k
N1 c b 0 0 dut
Cb b 0 10f
Cl c 0 10f
.ic v(c)=1.0 v(b)=0.8 v(vc)=1.5
.tran 1p 300p uic
.end
