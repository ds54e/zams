* three-state pad
.model n nmos level=1 vto=0.32 kp=200u tox=5n cgso=0.2n cgdo=0.2n is=1e-25
.model p pmos level=1 vto=-0.32 kp=100u tox=5n cgso=0.2n cgdo=0.2n is=1e-25
.model dd d is=1e-15 rs=5
.subckt inv a y vdd
mn y a 0 0 n w=2u l=0.1u
mp y a vdd vdd p w=4u l=0.1u
.ends
x0 en enb vdd inv
* nand(a,en) -> pg
mn1 pg a s1 0 n w=8u l=0.1u
mn2 s1 en t1 0 n w=8u l=0.1u
mn5 t1 nb 0 0 n w=16u l=0.1u
rb1 vdd nb 30k
rb2 nb 0 50k
cb nb 0 1p
mp1 pg a vdd vdd p w=8u l=0.1u
mp2 pg en vdd vdd p w=8u l=0.1u
* nor(a,enb) -> ng
mp3 s2 enb vdd vdd p w=16u l=0.1u
mp4 ng a s2 vdd p w=16u l=0.1u
mn3 ng a 0 0 n w=4u l=0.1u
mn4 ng enb 0 0 n w=4u l=0.1u
mpo y pg vdd vdd p w=100u l=0.1u
mno y ng 0 0 n w=50u l=0.1u
dn 0 y dd
dp y vdd dd
.ic v(nb)=1
.end
