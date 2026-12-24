* Symmetric StrongARM with source impedance and input capacitance
.include sky130.inc
Vdd vdd 0 1.8
Vin ip 0 .9
Vref in 0 .9
Rip ip vip 500
Rin in vin 500
Cip vip 0 100f
Cin vin 0 100f
Vclk clk 0 pulse(0 1.8 200p 20p 20p 1.5n 3n)
Xtail tail clk 0 0 nf
Xp dp vip tail 0 nf
Xn dn vin tail 0 nf
Xnp op on dn 0 nf
Xnn on op dp 0 nf
Xpp op on vdd vdd pf
Xpn on op vdd vdd pf
Xpre1 op clk vdd vdd pf
Xpre2 on clk vdd vdd pf
Xpre3 dp clk vdd vdd pf
Xpre4 dn clk vdd vdd pf
Cp op 0 10f
Cn on 0 10f
.tran 1p 1.2n 0 1p
.end
