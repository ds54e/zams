* digital output drives a resistor cell with a capacitor load
Vdd vdd 0 1
X1 q s cell
CL s 0 100f
.subckt cell a b
R1 a b 1k
.ends
.tran 5p 2n
.end
