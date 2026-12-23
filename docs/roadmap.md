# Zams roadmap

<a id="v0150-b01-profiler-decision"></a>

Releases ship when their checks pass. Plans can change and carry no dates.
About 30% of capacity is reserved for fixes. Multi-rate acceleration is
not scheduled. Pre-1.0 CLI, schemas and runner protocols may evolve freely
to improve design clarity; no v1.0 freeze is scheduled yet.

## v0.20.0 Large-scale RF

Two-tone and periodic noise analysis on circuits of up to 50,000 nodes,
plus driven harmonic-balance stability guards.

## Later themes (v0.21.0 through v0.34.0)

- Timing handoff (OpenSTA/OpenROAD), unified CLI/JSON/exit codes and 5-minute open-PDK onboarding
- Oscillators, multi-island CoSim (`RUNNER_V4`), live mixed-signal timing and cross-domain assertions
- Post-layout PEX speed, hierarchical DSPF, parasitic blame, dynamic ERC and convergence diagnostics
- Joint save/restart branching, RNM drift, Surfer FST and analog-macro timing handoff
- Variation/corners, SRAM bitcell yield, ADC/PLL noise, PMIC switching stability, SG13G2 RFIC, spatial electro-thermal, calibrated aging and passive-channel SI
