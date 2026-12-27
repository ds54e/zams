Drain current floor of one MOS
Vg g 0 1
Vd d 0 1
Vs d dd 0
N1 dd g 0 0 nm delvto=0
.model nm bsim4 type=1 delvto=-0.1
.tran 1n 10n
.assert i(vs) min=0.32m
.end
