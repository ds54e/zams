Integer-N PLL with a three-stage current-starved ring
Vdd vdd 0 1.8
.model n nmos (level=1 vto=0.4 kp=200u lambda=0.02)
.model p pmos (level=1 vto=-0.4 kp=100u lambda=0.02)
* NAND enable starts the first stage high.
Ven en 0 PWL(0 0 20p 0 30p 1.8)

.subckt macro en y vctrl vdd rn
Mp1 x osc vdd vdd p w=4u l=1u
Mpe x en vdd vdd p w=4u l=1u
Mn1 x osc a 0 n w=4u l=1u
Mne a en b 0 n w=4u l=1u
Ms1 b vctrl 0 0 n w=2u l=1u
Mp2 y x vdd vdd p w=4u l=1u
Mn2 y x c 0 n w=4u l=1u
Ms2 c vctrl 0 0 n w=2u l=1u
Mp3 osc y vdd vdd p w=4u l=1u
Mn3 osc y d 0 n w=4u l=1u
Ms3 d vctrl 0 0 n w=2u l=1u
Cx x 0 10f
Cy y 0 10f
Cz osc 0 10f
.ends
.subckt macro__svrnm en y vctrl vdd rn
Evco y 0 rn 0 1
.ends
Xcore en y vctrl vdd rn macro
Rbus rn 0 1g
* Resistor-limited pump, DC bias and lead-lag filter.
.model swp sw (ron=10 roff=1e12 vt=0.9 vh=0.05)
Sup vdd src up 0 swp
Sdn sink 0 dn 0 swp
Ru src vctrl 30k
Rd sink vctrl 30k
.param rbias_value=6.9k
Rbias vdd vctrl {rbias_value}
Rbleed vctrl 0 6k
C1 vctrl 0 500f
R1 vctrl filt 2k
C2 filt 0 200f
.tran 10p 80n
.end
