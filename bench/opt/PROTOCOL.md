# M35 preregistration

The twelve synthetic SPICE fixtures are a reproducible sizing experiment with
illustrative level-one devices. They do not qualify a foundry PDK. The numbered
cards in the OTA, current mirror and level shifter form a small binned process
library. For the level-one per-finger implementation use W/nf with nf parallel
copies. Native BSIM4 instead routes total W and its own nf through the bin selector.

Each suite row gives the circuit, analysis, two probes and inclusive lower and
upper limits in SI units. AC uses 10 MHz except the active filter at 2 MHz.
Transient probes measure the comparator and level shifter outputs, sense
amplifier differential and low level, and the first two specified VCO startup
edges. These checks cover selected metrics only.

Line three of each deck gives all initial tunable values. Continuous bounds are
0.5 and 2 times start. Integer nf and m range from 1 through 4. Use slow,
typical and fast process multipliers 0.9, 1 and 1.1 in order. Within each use
(supply volts, temperature Celsius) of (1.71,80), (1.8,27), (1.89,0) in order.
Confirm at least one failing limit at the initial full sweep of each circuit.

Use a 360 FE search budget per method and seed. Finish an in-progress
evaluation atomically and charge all work including overruns. Charge a
complete cold signoff in addition to search on any proposed success.
Count an unsuccessful baseline at exactly its budget for scoring. Record raw
counts separately. Use the median of CMA-ES seeds 1 through 5. Score a failed
adjoint search as zero against either baseline. Use the arithmetic mean of
the two central sorted ratios for the suite median. Expose opt only with at
least ten all-corner closures and median speedups of at least five against
both baselines and their per-circuit minimum. No gate depends on elapsed time.
