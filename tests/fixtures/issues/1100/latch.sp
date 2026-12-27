CMOS latch
.param lam=0
Vd d 0 1.8
.model n nmos(level=1 vto=0.5 kp=100u lambda={lam})
.model p pmos(level=1 vto=-0.5 kp=40u lambda={lam})
Mn1 q  qb 0 0 n w=2u l=1u
Mp1 q  qb d d p w=5u l=1u
Mn2 qb q  0 0 n w=2u l=1u
Mp2 qb q  d d p w=5u l=1u
.nodeset v(q)=0
.op
.end
