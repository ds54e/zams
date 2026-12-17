# Zams roadmap

The [changelog](../CHANGELOG.md) records shipped releases through `v0.6.0`. This roadmap outlines planned work from `v0.6.1` through `v0.7.0`. Join the design discussions on [GitHub Discussions](https://github.com/ds54e/zams/discussions).

## v0.6.1 through v0.7.0 planned milestones

| Milestone | Scope | How to evaluate it |
| --- | --- | --- |
| `v0.6.1` — SV-top, Verilator, raw `inout` & native Veryl co-sim | SV-as-top mixed-signal orchestration, raw single-pin `inout wire`, Verilator DPI backend, portable `EEnet` lowering, user-authored Verilog-AMS connect modules, and first-class Veryl integration (`Veryl.toml` / `view="veryl"` plus an optional standalone SV-free pure-Rust `zams-veryl-runner`). | Bit-exact event-log, trajectory, and cross-backend `--save-at`/`--restore` parity between the SV reference path and the standalone native Veryl runner on zero-delay RTL controllers. |
| `v0.6.2` — Large-PEX transient acceleration & coherent SAR FFT | Qualification and default promotion of opt-in large-PEX solver accelerations: expanded linear-PEX Block Schur condensation, coexisting `TRAL` + parallel `Colors` scatter + Modified/Chord Newton with `abstol`-derived voltage bypass and exact KCL endpoint certification, optional C batch OSDI evaluation, and stateful chord-depth / step-ladder tuning. | Extracted `b01_sar` runs in `<= 248 s` at 20T (`>= 2.5x` over `v0.5.2`) with `0.0 LSB` parity against `ngspice-47` KLU (`<= 1 ns` edge), `0 ULP` `{1, 20}`-thread determinism, a standard 64-point coherent SAR FFT Tier-3 gate (`<= 75 min`), and a 256-point coherent SAR FFT overnight qualification (`<= 5 h`, `<= 0.1 dB` SNDR diff). |
| `v0.7.0` — RF preconditioning & adjoint yield | Preconditioned multi-tone and autonomous Harmonic Balance (`hb`/`pac`/`pnoise`/envelope) for large extracted RF blocks and adjoint-accelerated high-sigma yield and sensitivity screening. | Multi-tone extracted VCO/LNA/mixer phase noise and conversion gain verified against time-domain steady-state references with deterministic thread scaling. |

## Proposing work

A useful proposal names a circuit, an independent reference, and a measurable acceptance criterion. See [limits](limits.md) and [contributing](../CONTRIBUTING.md).
