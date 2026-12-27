divider with a random resistor and an optional crossing time
.param z=agauss(0,1,1)
.subckt cell i o
Ra i o {1k*(1+0.05*z)}
Rb o 0 1k
.ends
V1 in 0 PWL(0 0 1n 1 5n 1)
Xdut in out cell
.tran 10p 5n
.meas tran pk MAX v(out)
.meas tran t5 WHEN v(out)=0.5 RISE=1
.end
