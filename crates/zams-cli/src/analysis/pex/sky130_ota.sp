* 1.8 V folded differential stage driving a Miller-compensated common source
.include sky130.inc
Vdd vdd 0 1.8
Vin inp 0 0.9 ac 1
Vprobe out fb 0
Vfold vb 0 0.55
Itail tail 0 30u
Xminus a fb tail 0 nf
Xplus b inp tail 0 nf
Ileft vdd a 32u
Iright vdd b 32u
Xfoldl mirror vb a vdd pf
Xfoldr hi vb b vdd pf
Xdiode mirror mirror 0 0 nf
Xmirror hi mirror 0 0 nf
Ibias bias 0 25u
Xref bias bias vdd vdd pf
Xload out bias vdd vdd pf
Xdrive out hi 0 0 nf
Rz hi mz 150
Cm mz out 500f
Cl out 0 2p
.stb Vprobe dec 5 1meg 100meg
.end
