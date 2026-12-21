Single-pole thermal noise filter with unit small-signal drive
Vin in 0 DC 0 AC 1 PWL(0 0 1u 1m 2u 1m 3u 0)
Rin in out 1k
Cload out 0 1n
.temp 27
.ac dec 2 10k 1meg
.noise V(out) Vin dec 2 10k 1meg
.trannoise fmax=10meg seed=1234
.tran 100n 5u
.end
