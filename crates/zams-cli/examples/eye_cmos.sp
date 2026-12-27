Inverting CMOS driver with inductive interconnect
.option reltol=1e-10 vntol=1e-12 abstol=1e-15
.param vtn=0.32 width=32u
Vdd vdd 0 1.1
Vin g 0 PWL(0 1.1 130p 1.1 150p 0 390p 0 416p 1.1 514p 1.1 534p 0 646p 0 672p 1.1)
Mn out g 0 0 nmod w={width} l=180n
.model nmod NMOS(level=1 vto={vtn} kp=200u lambda=0.035 cox=0.0013 cgdo=0.1n)
Mp out g vdd vdd pmod w=71u l=190n
.model pmod PMOS(level=1 vto=-0.34 kp=105u lambda=0.03 cox=0.0015 cgdo=0.1n)
Rline out s 20
Lline s rx 1.2n
Cload rx 0 750f
Rterm rx 0 125
.tran 2p 768p
.end
