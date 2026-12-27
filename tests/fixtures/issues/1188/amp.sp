amplifier with an unused pull-down switch
.model mn nmos level=54 vth0=.5 rbodymod=1 tnoimod=1
Vdd vdd 0 1.8
Vin in 0 dc 0.7 ac 1
Rg in g 1k
M1 out g 0 0 mn w=10u l=1u
Rd vdd out 10k
Cl out 0 100f
Ven en 0 0
M2 out en 0 0 mn w=2u l=.15u
.sens v(out) ac lin 1 1meg 1meg
.end
