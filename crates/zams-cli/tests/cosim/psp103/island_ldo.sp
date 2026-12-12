SG13G2 PMOS pass LDO with feedback and a digitally switched load
.include "@MODELS@"
.include "@DEVICES@"
.option temp=27 tnom=27 reltol=1e-6 vntol=1e-9 abstol=1e-15 method=trap
Idd 0 vdd 2.1
Rdd vdd 0 1
Iref 0 ref 1.8
Rref ref 0 1
Ibias 0 gate 1.52
Rgate gate 0 1
Gamp 0 gate out ref 6
Xpass out gate vdd vdd pf
Cout out 0 1p
Rbleed out 0 200k
* The load pin switches approximately 80 uA from the regulated output.
Rload_pin load 0 1meg
Gload out 0 load 0 38u
.tran 25p 7000p 0 25p
.end
