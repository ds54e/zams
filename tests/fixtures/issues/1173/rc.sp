RC with a voltage-dependent resistor at 0 V DC
V1 in 0 dc 1 ac 1
R0 in out 1k
Ra out m 300
Rz m z r='2k*(1+0.02*abs(v(out,z)))'
Cc z 0 100p
.sens v(out) ac lin 1 1meg 1meg
.end
