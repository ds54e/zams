Warm VBIC stage, unrelated load switch
Vdd vdd 0 1.5
Rl vdd c 1k
Vb b 0 0.75
N1 c b 0 0 dut
.model dut vbic13_4t sw_et=1 rth=300 cth=1n rcx=20 rci=20 rbx=20 rbi=20 re=5 cje=5f cjc=3f tf=1p
S1 vdd x ctrl 0 sm
R9 x 0 10k
Vc ctrl 0 PULSE(0 1 50n 1n 1n 500n 1u)
.model sm sw ron=1 roff=1g vt=0.5 vh=0
.tran 1n 200n
.end
