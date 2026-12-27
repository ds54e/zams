let and .param share a name
.param thr=0.5 tx=0.9u
V1 a 0 PWL(0 0 1u 1)
R1 a 0 1k
.control
let tx=0.1u
tran 10n 1u
let thr=0.2
print thr tx
let w=v(a)
meas tran t_copy when w=thr
meas tran t_node when v(a)=thr
meas tran v_node find v(a) at=tx
meas tran lo min v(a) from=tx
let thr=0.8
meas tran again when v(a)=thr
.endc
.end
