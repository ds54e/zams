# Zams roadmap

The [changelog](../CHANGELOG.md) covers releases through `v0.8.0`. The milestones below are development targets. Each includes a way to check progress on a real circuit.

## v0.9.0 through v1.0.0 planned milestones

| Milestone | Planned work | How to evaluate it |
| --- | --- | --- |
| `v0.9.0` | **Cell characterization** with `zams char` and Liberty `.lib` export, plus **6T SRAM high-sigma transient Monte Carlo (MC)** | Check Liberty delay and transition tables against transient sweeps. Replay SRAM read and write failures and compare tail probabilities with a reference simulator. |
| `v1.0.0` | **1M-node post-layout transient** simulation, `.trannoise` and dynamic IR-drop analysis with `zams pdn` | Record runtime and peak memory on a million-node extraction. Check noise spectra against an RC reference and compare peak supply droop and its timing with a SPICE transient simulation of a pulsed grid. |

Further RF work, including multi-tone harmonic balance preconditioning and large extracted RF blocks, is deferred until after `v0.9`.

## Proposing work

A useful proposal names a circuit, an independent reference, and a measurable acceptance criterion. See [limits](limits.md), [contributing](../CONTRIBUTING.md) and [GitHub Discussions](https://github.com/ds54e/zams/discussions).
