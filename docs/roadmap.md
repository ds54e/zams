# Zams roadmap

The [changelog](../CHANGELOG.md) records shipped releases through `v0.4.3`. This roadmap outlines planned work for `v0.4.4` and `v0.5.0`. Join the design discussions on [GitHub Discussions](https://github.com/ds54e/zams/discussions).

## v0.4.4 planned goals

| Priority | How to evaluate it |
| --- | --- |
| Wire `.tran ... UIC` in the CLI | Run SPICE/Spectre `.tran ... UIC` decks through `zams sim` with capacitor `ic=` charge conservation, checkpoint identity binding, and explicit diagnostics for unsupported analyses. |
| Elaboration, waveform, and PEX throughput | Cut peak RSS on large hierarchical open-PDK decks, accelerate `XWF2`/LZ4 waveform I/O, and speed up SPEF/DSPF parsing and TICER RC reduction while preserving `0 ULP` `{1, 20}`-thread determinism. |
| Open-PDK breadth (GF180MCU & BSIM3v3) | Qualify GF180MCU (`sm141064.ngspice`) and clean BSD-3 BSIM3v3 compact models alongside SG13G2 (PSP103) and SKY130 (BSIM4 4.8.3 ECL-2.0). |
| Re-seal public benchmarks with full provenance | Re-run `./scripts/zams-bench.sh --warmup 1 --repeats 3` on `v0.4.4` with explicit release version and toolchain provenance in `docs/status.md`. |

## v0.5.0 horizon

Candidate work includes broader full-subsystem open-PDK benchmarks (SAR ADCs, PLLs, and RCX post-layout blocks), deeper OSDI 0.5 compact-model coverage, expanded AC/noise/RF cross-verification against independent references, and hardened mixed-signal co-simulation replay. A useful proposal names a circuit, a reference, and a measurable acceptance criterion. See [limits](limits.md) and [contributing](../CONTRIBUTING.md).
