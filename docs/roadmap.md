# Zams roadmap

The [changelog](../CHANGELOG.md) records shipped releases through `v0.5.0`. This roadmap outlines planned work for `v0.5.1` and beyond. Join the design discussions on [GitHub Discussions](https://github.com/ds54e/zams/discussions).

## v0.5.1 planned goals

| Priority | How to evaluate it |
| --- | --- |
| Open-PDK breadth (GF180MCU, BSIM3v3, TR-1um) | Qualify GF180MCU (`sm141064.ngspice`) 6-bit SAR ADC, clean BSD-3 BSIM3v3 compact models, and TR-1um analog blocks alongside SG13G2 (PSP103) and SKY130 (BSIM4 4.8.3 ECL-2.0). |
| Full 256-point SKY130 SAR ADC FFT & RCX subsystems | Extend the verified SKY130 SAR ADC from 4 conversions to full 256-sample coherent FFT (SNDR/ENOB parity vs `ngspice-47` KLU) and qualify post-layout RCX Video DAC and PLL blocks. |
| Large-circuit DC sweep & transient throughput | Accelerate multi-point DC sweeps (e.g., 256-code Video DAC sweep warm-starting and LU factor reuse) and multi-threaded OSDI transient evaluation while preserving `0 ULP` `{1, 20}`-thread determinism. |
| Deeper OSDI 0.5 & RF cross-verification | Expand OSDI 0.5 compact-model coverage, AC/noise/RF (`hb`/`pac`/`pnoise`) cross-verification against independent references, and hardened mixed-signal co-simulation replay. |

## Beyond v0.5.1

Candidate work includes broader open-PDK PDK/subcircuit qualification, Verilog-AMS behavioral coverage, and large-scale extracted parasitic reduction. A useful proposal names a circuit, a reference, and a measurable acceptance criterion. See [limits](limits.md) and [contributing](../CONTRIBUTING.md).
