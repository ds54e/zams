1.2 V LDO with 4-bit offset trim
Vdd vdd 0 1.8
.model n nmos (level=1 vto=0.35 kp=200u lambda=0.02)
.model p pmos (level=1 vto=-0.4 kp=100u lambda=0.02)
* Each enabled branch adds 12.5 uS times its bit weight.
* Zero code gives 480 mV, midscale gives 600 mV.
Rtop vdd ref 3750
Rbot ref 0 1363.636
.model select sw (ron=10 roff=1e12 vt=0.9 vh=0.05)
S0 vdd t0 b0 0 select
S1 vdd t1 b1 0 select
S2 vdd t2 b2 0 select
S3 vdd t3 b3 0 select
R0 t0 ref 79990
R1 t1 ref 39990
R2 t2 ref 19990
R3 t3 ref 9990
Cref ref 0 4p
* Differential error amplifier drives the PMOS gate high when fb > ref.

.subckt macro ref out gate vdd rn
Ib vdd tail 100u
Mf mir fb tail vdd p w=10u l=1u
Mr gate ref tail vdd p w=10u l=1u
Mdiode mir mir 0 0 n w=10u l=1u
Mmirror gate mir 0 0 n w=10u l=1u
Cgate gate 0 1f
Mpass out gate vdd vdd p w=100u l=1u
Rupper out fb 10k
Rlower fb 0 10k
Cout out 0 100p
.ends
.subckt macro__svrnm ref out gate vdd rn
* Trim reference from the SV code. A compensated transconductance loop
* represents the error amplifier, pass device and output pole.
Berr err 0 V=v(rn)-v(out)
Rcomp err gate 1k
Ccomp gate 0 495f
Gpass 0 out gate 0 0.412371134
Rfeedback out 0 20k
Cout out 0 94p
.ends
Xcore ref out gate vdd rn macro
Rbus rn 0 1g
Rload out 0 1200
Iload out 0 PWL(0 0 200n 0 200.01n 500u)
* Positive reference offset exercises the downward correction under load.
Ioffset 0 ref PWL(0 0 240n 0 240.01n 15u)
.tran 100p 300n
.end
