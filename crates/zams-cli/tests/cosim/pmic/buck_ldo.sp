3.3 V pulse-skipping buck and 1.2 V behavioral LDO
Vdd vdd 0 3.3
* The mapped push-pull output drives the synchronous half bridge.
Rw sw winding 4.7
L1 winding buck 4.7u
Cbulk buck 0 2.2u
Rbleed buck 0 1k
* The pass element draws its load current from the buck. Current is limited
* by both error-amplifier demand (1 A/V) and available headroom (2 ohm).
Bpass buck ldo I=max(0,min(1.2-v(ldo),(v(buck)-v(ldo))/2))
Cout ldo 0 100n
Rload ldo 0 240
* A 20 ns load edge adds 20 mA from 40 to 70 us.
Istep ldo 0 PWL(0 0 40u 0 40.02u 20m 70u 20m 70.02u 0)
.option method=gear reltol=1e-4
.tran 2n 100u
.end
