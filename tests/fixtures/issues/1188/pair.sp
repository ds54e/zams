Differential pair
.model mn nmos level=54 vth0=.5 tnoimod=1
Vdd vdd 0 1.8
Vin in 0 1.1 ac 1
Vref ref 0 .7
M1 out in tail 0 mn w=10u l=1u
M2 oth ref tail 0 mn w=10u l=1u
I1 tail 0 50u
Rd vdd out 10k
R2 vdd oth 10k
Cl out 0 100f
.sens v(out) ac lin 1 1meg 1meg
.end
