Terminated NRZ driver and two-section RC link
.option reltol=1e-10 vntol=1e-12 abstol=1e-15
.param driver=65 load=1.4p
Vtx in 0 PWL(0 0 510p 0 550p 1.2 1510p 1.2 1580p 0 2010p 0 2050p 1.2 2510p 1.2 2580p 0)
Rdrv in mid {driver}
Cline mid 0 400f
Rline mid rx 18
Cload rx 0 {load}
Rterm rx 0 220
.tran 2p 3n
.end
