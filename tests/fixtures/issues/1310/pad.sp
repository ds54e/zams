* three-state pad
.model n nmos level=1 vto=0.32 kp=200u tox=5n cgso=0.2n cgdo=0.2n
.model p pmos level=1 vto=-0.32 kp=100u tox=5n cgso=0.2n cgdo=0.2n
* enb = not en
mn1 enb en 0 0 n w=1u l=0.1u
mp1 enb en vdd vdd p w=2u l=0.1u
* gp = nand(a, en)
mn2 gp a x 0 n w=2u l=0.1u
mn3 x en 0 0 n w=2u l=0.1u
mp2 gp a vdd vdd p w=2u l=0.1u
mp3 gp en vdd vdd p w=2u l=0.1u
* gn = nor(a, enb)
mp4 gn a z vdd p w=4u l=0.1u
mp5 z enb vdd vdd p w=4u l=0.1u
mn4 gn a 0 0 n w=1u l=0.1u
mn5 gn enb 0 0 n w=1u l=0.1u
* output stage
mpo o gp vdd vdd p w=20u l=0.1u
mno o gn 0 0 n w=10u l=0.1u
rs o y 5
rp y vdd 1meg
.temp -40
.end
