* Two-phase charge-transfer integrator. Cs samples Vin on phi1 and transfers
* charge to the inverter summing node on phi2. Cf integrates, Rdc sets bias.
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
.option temp=27 tnom=27 method=trap trtol=7 reltol=1e-4 abstol=1e-12 vntol=1e-6
Vdd vdd 0 1.2
Vin in 0 0.75
V1 phi1 0 PULSE(0 1.2 50p 20p 20p 380p 1n)
V2 phi2 0 PULSE(0 1.2 550p 20p 20p 380p 1n)
Nsample plate phi1 in 0 sg13g2_lv_nmos_psp w=5e-7 l=1.3e-7
Ntransfer sum phi2 plate 0 sg13g2_lv_nmos_psp w=5e-7 l=1.3e-7
Cs plate 0 2e-14
Np out sum vdd vdd sg13g2_lv_pmos_psp w=1e-6 l=1.3e-7
Nn out sum 0 0 sg13g2_lv_nmos_psp w=5e-7 l=1.3e-7
Cf out sum 2e-13
Rdc out sum 10meg
Co out 0 1e-14
.ic v(plate)=0.6 v(sum)=0.6 v(out)=0.6
.tran 20p 8n
.control
pre_osdi osdi/psp103.osdi
.endc
.end
