* Synchronous buck with non-overlapping high/low gate drives and load step.
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
.option temp=27 tnom=27 method=trap trtol=7 reltol=1e-4 abstol=1e-12 vntol=1e-6
Vdd vdd 0 1.2
Vhi hi 0 PULSE(1.2 0 100p 20p 20p 400p 1n)
Vlo lo 0 PULSE(0 1.2 560p 20p 20p 480p 1n)
Nhigh sw hi vdd vdd sg13g2_lv_pmos_psp w=1e-6 l=1.3e-7 mult=32
Nlow sw lo 0 0 sg13g2_lv_nmos_psp w=5e-7 l=1.3e-7 mult=32
Csw sw 0 2e-13
Lout sw esr 1e-7
Rw esr out 8
Cout out 0 1e-11
Rload out 0 500
Iload out 0 PULSE(0 100u 3.03n 50p 50p 2n 10n)
.tran 20p 8n
.control
pre_osdi osdi/psp103.osdi
.endc
.end
