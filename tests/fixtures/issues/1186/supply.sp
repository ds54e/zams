* LC oscillator with its tank on a 5 V supply
Vdd vdd 0 5
L1 a vdd 1u
C1 a vdd 1n
B1 a vdd I=-400u*v(a,vdd)+400u*v(a,vdd)*v(a,vdd)*v(a,vdd)
I0 a 0 PWL(0 0 1n 1u 50n 1u 51n 0)
.tran 1n 200u
.end
