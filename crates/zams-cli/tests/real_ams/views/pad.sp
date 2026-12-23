Closed-loop PMOS pad with a hysteretic charge controller
Vdd vdd 0 1.8
.model p pmos (level=1 vto=-0.4 kp=100u)
.subckt macro gate out vdd rn
Mp out gate vdd vdd p w=714.285714u l=1u
.ends
.subckt macro__svrnm gate out vdd rn
* The SV command sets the unloaded voltage. Match the PMOS
* differential output resistance near the middle of the load step.
.model swpad sw (ron=10.11 roff=1e12 vt=0.9 vh=0.05)
Son vdd out rn 0 swpad
.ends
Xcore gate out vdd rn macro
Rgate gate 0 1g
Rbus rn 0 1g
Rbleed out 0 100k
Cpad out 0 50p
Istep out 0 PWL(0 0 5n 0 5.01n 1m 20n 1m 20.01n 2m 40n 2m 40.01n 0)
.tran 5p 55n
.end
