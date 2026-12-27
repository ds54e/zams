SG13G2 HBT, unrelated load switch
.lib "cornerHBT.lib" hbt_typ
Vdd vdd 0 1.5
Rl vdd c 1k
Vb b 0 0.75
X1 c b 0 0 npn13G2
S1 vdd x ctrl 0 sm
R9 x 0 10k
Vc ctrl 0 PULSE(0 1 50n 1n 1n 500n 1u)
.model sm sw ron=1 roff=1g vt=0.5 vh=0
.tran 1n 200n
.end
