* Educational static CMOS with 0.25 fF/um gate and 0.3 fF/node diffusion storage.
.subckt INVX4 A Z VDD VSS
M1 Z A VSS VSS dn w=4u l=0.1u
M2 Z A VDD VDD up w=4u l=0.1u
CgA A VSS 2f
CZ Z VSS 0.3f
.ends
.subckt inv1 A Z VDD VSS
M1 Z A VSS VSS dn w=1u l=0.1u
M2 Z A VDD VDD up w=1u l=0.1u
CgA A VSS 0.5f
CZ Z VSS 0.3f
.ends
.subckt BUF A Z VDD VSS
Xout mid Z VDD VSS inv1
Xin A mid VDD VSS inv1
.ends
.subckt nd A B Z VDD VSS
M1 Z A n VSS dn w=2u l=0.1u
M2 n B VSS VSS dn w=2u l=0.1u
M3 Z A VDD VDD up w=1u l=0.1u
M4 Z B VDD VDD up w=1u l=0.1u
CgA A VSS 0.75f
CgB B VSS 0.75f
CZ Z VSS 0.3f
Cn n VSS 0.3f
.ends
.subckt nr A B Z VDD VSS
M1 Z A p VDD up w=2u l=0.1u
M2 p B VDD VDD up w=2u l=0.1u
M3 Z A VSS VSS dn w=1u l=0.1u
M4 Z B VSS VSS dn w=1u l=0.1u
CgA A VSS 0.75f
CgB B VSS 0.75f
CZ Z VSS 0.3f
Cp p VSS 0.3f
.ends
.subckt NAND3 A B C Z VDD VSS
M1 Z A n1 VSS dn w=3u l=0.1u
M2 n1 B n2 VSS dn w=3u l=0.1u
M3 n2 C VSS VSS dn w=3u l=0.1u
M4 Z A VDD VDD up w=1u l=0.1u
M5 Z B VDD VDD up w=1u l=0.1u
M6 Z C VDD VDD up w=1u l=0.1u
CgA A VSS 1f
CgB B VSS 1f
CgC C VSS 1f
CZ Z VSS 0.3f
Cn1 n1 VSS 0.3f
Cn2 n2 VSS 0.3f
.ends
.subckt NOR3 A B C Z VDD VSS
M1 Z A p1 VDD up w=3u l=0.1u
M2 p1 B p2 VDD up w=3u l=0.1u
M3 p2 C VDD VDD up w=3u l=0.1u
M4 Z A VSS VSS dn w=1u l=0.1u
M5 Z B VSS VSS dn w=1u l=0.1u
M6 Z C VSS VSS dn w=1u l=0.1u
CgA A VSS 1f
CgB B VSS 1f
CgC C VSS 1f
CZ Z VSS 0.3f
Cp1 p1 VSS 0.3f
Cp2 p2 VSS 0.3f
.ends
.subckt NAND4 A B C D Z VDD VSS
M1 Z A n1 VSS dn w=4u l=0.1u
M2 n1 B n2 VSS dn w=4u l=0.1u
M3 n2 C n3 VSS dn w=4u l=0.1u
M4 n3 D VSS VSS dn w=4u l=0.1u
M5 Z A VDD VDD up w=1u l=0.1u
M6 Z B VDD VDD up w=1u l=0.1u
M7 Z C VDD VDD up w=1u l=0.1u
M8 Z D VDD VDD up w=1u l=0.1u
CgA A VSS 1.25f
CgB B VSS 1.25f
CgC C VSS 1.25f
CgD D VSS 1.25f
CZ Z VSS 0.3f
Cn1 n1 VSS 0.3f
Cn2 n2 VSS 0.3f
Cn3 n3 VSS 0.3f
.ends
.subckt NOR4 A B C D Z VDD VSS
M1 Z A p1 VDD up w=4u l=0.1u
M2 p1 B p2 VDD up w=4u l=0.1u
M3 p2 C p3 VDD up w=4u l=0.1u
M4 p3 D VDD VDD up w=4u l=0.1u
M5 Z A VSS VSS dn w=1u l=0.1u
M6 Z B VSS VSS dn w=1u l=0.1u
M7 Z C VSS VSS dn w=1u l=0.1u
M8 Z D VSS VSS dn w=1u l=0.1u
CgA A VSS 1.25f
CgB B VSS 1.25f
CgC C VSS 1.25f
CgD D VSS 1.25f
CZ Z VSS 0.3f
Cp1 p1 VSS 0.3f
Cp2 p2 VSS 0.3f
Cp3 p3 VSS 0.3f
.ends
.subckt AOI21 A B C Z VDD VSS
M1 Z A n VSS dn w=2u l=0.1u
M2 n B VSS VSS dn w=2u l=0.1u
M3 Z C VSS VSS dn w=1u l=0.1u
M4 Z A p VDD up w=2u l=0.1u
M5 Z B p VDD up w=2u l=0.1u
M6 p C VDD VDD up w=2u l=0.1u
CgA A VSS 1f
CgB B VSS 1f
CgC C VSS 0.75f
CZ Z VSS 0.3f
Cn n VSS 0.3f
Cp p VSS 0.3f
.ends
.subckt OAI21 A B C Z VDD VSS
M1 Z A p VDD up w=2u l=0.1u
M2 p B VDD VDD up w=2u l=0.1u
M3 Z C VDD VDD up w=1u l=0.1u
M4 Z A n VSS dn w=2u l=0.1u
M5 Z B n VSS dn w=2u l=0.1u
M6 n C VSS VSS dn w=2u l=0.1u
CgA A VSS 1f
CgB B VSS 1f
CgC C VSS 0.75f
CZ Z VSS 0.3f
Cn n VSS 0.3f
Cp p VSS 0.3f
.ends
.subckt AOI22 A B C D Z
+ VDD VSS
M1 Z A n1 VSS dn w=2u l=0.1u
M2 n1 B VSS VSS dn w=2u l=0.1u
M3 Z C n2 VSS dn w=2u l=0.1u
M4 n2 D VSS VSS dn w=2u l=0.1u
M5 Z A p VDD up w=2u l=0.1u
M6 Z B p VDD up w=2u l=0.1u
M7 p C VDD VDD up w=2u l=0.1u
M8 p D VDD VDD up w=2u l=0.1u
CgA A VSS 1f
CgB B VSS 1f
CgC C VSS 1f
CgD D VSS 1f
CZ Z VSS 0.3f
Cn1 n1 VSS 0.3f
Cn2 n2 VSS 0.3f
Cp p VSS 0.3f
.ends
.subckt OAI22 A B C D Z VDD VSS
M1 Z A p1 VDD up w=2u l=0.1u
M2 p1 B VDD VDD up w=2u l=0.1u
M3 Z C p2 VDD up w=2u l=0.1u
M4 p2 D VDD VDD up w=2u l=0.1u
M5 Z A n VSS dn w=2u l=0.1u
M6 Z B n VSS dn w=2u l=0.1u
M7 n C VSS VSS dn w=2u l=0.1u
M8 n D VSS VSS dn w=2u l=0.1u
CgA A VSS 1f
CgB B VSS 1f
CgC C VSS 1f
CgD D VSS 1f
CZ Z VSS 0.3f
Cn n VSS 0.3f
Cp1 p1 VSS 0.3f
Cp2 p2 VSS 0.3f
.ends
.subckt AND2 A B Z VDD VSS
X1 A B n VDD VSS nd
X2 n Z VDD VSS inv1
.ends
.subckt OR2 A B Z VDD VSS
X1 A B n VDD VSS nr
X2 n Z VDD VSS inv1
.ends
.subckt AND3 A B C Z VDD VSS
X1 A B C n VDD VSS NAND3
X2 n Z VDD VSS inv1
.ends
.subckt OR3 A B C Z VDD VSS
X1 A B C n VDD VSS NOR3
X2 n Z VDD VSS inv1
.ends
.subckt XOR2 A B Z VDD VSS
X1 A an VDD VSS inv1
X2 B bn VDD VSS inv1
X3 A B an bn Z VDD VSS AOI22
.ends
.subckt XNOR2 A B Z VDD VSS
X1 A an VDD VSS inv1
X2 B bn VDD VSS inv1
X3 A bn an B Z VDD VSS AOI22
.ends
.subckt MUX2 A B C Z VDD VSS
X1 A an VDD VSS inv1
X2 B bn VDD VSS inv1
X3 C bar VDD VSS inv1
X4 an bar bn C Z VDD VSS AOI22
.ends
.subckt MAJ3 A B C Z VDD VSS
* Invert AB + C(A+B), followed by an inverter.
M1 mid A n1 VSS dn w=2u l=0.1u
M2 n1 B VSS VSS dn w=2u l=0.1u
M3 mid C n2 VSS dn w=2u l=0.1u
M4 n2 A VSS VSS dn w=2u l=0.1u
M5 n2 B VSS VSS dn w=2u l=0.1u
M6 mid A p1 VDD up w=3u l=0.1u
M7 mid B p1 VDD up w=3u l=0.1u
M8 p1 C VDD VDD up w=2u l=0.1u
M9 p1 A p2 VDD up w=3u l=0.1u
M10 p2 B VDD VDD up w=3u l=0.1u
CgA A VSS 2.5f
CgB B VSS 2.5f
CgC C VSS 1f
Cm mid VSS 0.3f
Cn1 n1 VSS 0.3f
Cn2 n2 VSS 0.3f
Cp1 p1 VSS 0.3f
Cp2 p2 VSS 0.3f
X1 mid Z VDD VSS inv1
.ends
