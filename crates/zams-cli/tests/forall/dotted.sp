Subtick comparator inside a dotted instance
Vdd vdd 0 1.2
.subckt cell ref
Vout c.mp ref PWL(0 0 10p 0 11p 1)
Rpin p.in ref 1k
Vpor p.or ref 1
.ends
X.1 0 cell
.tran 0.25p 20p
.end
