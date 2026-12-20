# Zams roadmap

The [changelog](../CHANGELOG.md) covers releases through `v0.9.0`, including [Veryl and Celox co-simulation](cosim.md).

## v1.0.0 targets

| Planned work | How to evaluate it |
| --- | --- |
| **1M-node post-layout transient** simulation, `.trannoise` and dynamic IR-drop analysis with `zams pdn` | Record runtime and peak memory on a million-node extraction. Check noise spectra against an RC reference and compare peak supply droop and its timing with a SPICE transient simulation of a pulsed grid. |

## Unscheduled work

- Check Liberty `.lib` delay and transition tables from the proposed `zams char` command against transient sweeps.
- Replay 6T SRAM read and write failures and compare high-sigma Monte Carlo tail probabilities with a reference simulator.
- Evaluate multi-tone harmonic balance preconditioning on large extracted RF blocks.

## Proposing work

A useful proposal names a circuit, an independent reference, and a measurable acceptance criterion. See [limits](limits.md), [contributing](../CONTRIBUTING.md) and [GitHub Discussions](https://github.com/ds54e/zams/discussions).
