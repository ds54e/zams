Two nonoverlapping phases sample the input then share charge with the hold cap
.model gate sw(ron=50 roff=1e12 vt=0.9 vh=0.1)
Vin in 0 PWL(0 0.2 20n 1.6 40n 0.2)
Vsample phi1 0 PULSE(0 1.8 1n 200p 200p 3n 10n)
Vshare phi2 0 PULSE(0 1.8 6n 200p 200p 3n 10n)
Ssample in sample phi1 0 gate
Sshare sample out phi2 0 gate
Csample sample 0 1p
Chold out 0 2p
Rleak out 0 10meg
.tran 500p 40n 0 25p
.end
