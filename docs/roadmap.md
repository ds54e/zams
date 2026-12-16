# Zams roadmap

The [changelog](../CHANGELOG.md) records shipped releases through `v0.5.1`. This roadmap outlines planned work from `v0.5.2` through `v0.7.0`. Join the design discussions on [GitHub Discussions](https://github.com/ds54e/zams/discussions).

## v0.5.2 through v0.7.0 planned milestones

| Milestone | Scope | How to evaluate it |
| --- | --- | --- |
| `v0.5.2` — Open-PDK silicon, 256-point SAR FFT, RCX reduction & Windows x64 | Qualify GF180MCU 6-bit SAR ADC, cleanroom BSIM3v3.3, and TR-1um analog blocks; accelerate large-OSDI transient throughput (amortizing BSIM4 device evaluations, Newton iterations, and sparse LU work) to extend SKY130 SAR ADC to 256-sample coherent FFT; qualify post-layout RCX Video DAC/PLL with 2-stage block Schur reduction; add native Windows x64 (`x86_64-pc-windows-msvc`) CI & release binaries; complete OSDI 0.5 and parallel `.dc` / solver default promotions. | Full 256-sample SAR SNDR/ENOB and post-layout RCX waveforms verified against `ngspice-47` KLU within explicit error bounds, plus green `windows-latest` CI & release smoke tests, preserving `0 ULP` `{1, 20}`-thread determinism. |
| `v0.6.0` — SPICE-top mixed-signal co-simulation | Per-instance view-swapping (`spice`/`osdi`/`svrnm`/`rtl`) on unmodified SPICE/Spectre top netlists, automatic connect-module insertion (`L2E`/`E2L`/split-`Bidir`/`E2R`/`R2E`/`EE2E`), scoped IE cards (`amsd` / IEEE `config` / native) with `vsup=auto` and `--ie-report`, automatic `real` port wrapping, `-f` filelists, and a peer-agnostic Unix-socket lockstep protocol. | Unmodified SG13G2 Dual-LDO, SSTL-2, SKY130 SAR ADC, and SG13G2 PLL top netlists run across all-SPICE, SPICE+RTL, and single-subblock SVRNM configs with `0 ULP` `{1, 20}`-thread determinism and bit-exact checkpoint replay across Icarus and Xezim. |
| `v0.6.1` — SV-top, Verilator, raw `inout` & native Veryl co-sim | SV-as-top mixed-signal orchestration, raw single-pin `inout wire`, Verilator DPI backend, portable `EEnet` lowering, user-authored Verilog-AMS connect modules, and first-class Veryl integration (`Veryl.toml` / `view="veryl"` plus an optional standalone SV-free pure-Rust `zams-veryl-runner`). | Bit-exact event-log, trajectory, and cross-backend `--save-at`/`--restore` parity between the SV reference path and the standalone native Veryl runner on zero-delay RTL controllers. |
| `v0.7.0` — RF preconditioning & adjoint yield | Preconditioned multi-tone and autonomous Harmonic Balance (`hb`/`pac`/`pnoise`/envelope) for large extracted RF blocks and adjoint-accelerated high-sigma yield and sensitivity screening. | Multi-tone extracted VCO/LNA/mixer phase noise and conversion gain verified against time-domain steady-state references with deterministic thread scaling. |

## Proposing work

A useful proposal names a circuit, an independent reference, and a measurable acceptance criterion. See [limits](limits.md) and [contributing](../CONTRIBUTING.md).
