# Zams roadmap

<a id="v0150-b01-profiler-decision"></a>

Releases ship when their checks pass. Plans can change and carry no dates.
About 30% of capacity is reserved for fixes. Multi-rate acceleration is
not scheduled. Pre-1.0 CLI, schemas and runner protocols may evolve freely
to improve design clarity; no v1.0 freeze is scheduled yet.

## Shipped release v0.19.0

The release included extracted RC scaling, device evaluation and convergence improvements, shared analysis diagnostics and 28 corrections after v0.18.0.

## Current release candidate v0.20.0

[Large-scale LPTV analysis](../bench/m39.md) reaches 50,000 nodes.
[Two-tone RF](../bench/m40.md) adds QPHB and QPNOISE, with a stability
guard for driven HB and QPHB. [Event-driven Poincaré shooting](../bench/m41.md)
supports per-instance power and cycle energy. See the [release notes](../.github/release-notes/v0.20.0.md)
for the 16 corrections after v0.19.0.

## v0.21.0 through v0.34.0 themes

- Timing handoff (OpenSTA/OpenROAD), unified CLI/JSON/exit codes and 5-minute open-PDK onboarding
- Oscillators, multi-island CoSim (`RUNNER_V4`), live mixed-signal timing and cross-domain assertions
- Post-layout PEX speed, hierarchical DSPF, parasitic blame, dynamic ERC and convergence diagnostics
- Joint save/restart branching, RNM drift, Surfer FST and analog-macro timing handoff
- Variation/corners, SRAM bitcell yield, ADC/PLL noise, PMIC switching stability, SG13G2 RFIC, spatial electro-thermal, calibrated aging and passive-channel SI
