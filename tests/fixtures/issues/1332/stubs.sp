Shunted plate resistors
V1 in 0 PULSE(0 1 0 1n 1n 1 2)
R1 in o 1k
.subckt sky130_fd_pr__cap_mim_m3_1 p n
Cplate p a 1p
Rplate a b 1k
Rvia n b 1k
.ends
X1 0 o sky130_fd_pr__cap_mim_m3_1
X2 0 o sky130_fd_pr__cap_mim_m3_1
Cstub o tap 1p
.tran 1n 4n uic
.end
