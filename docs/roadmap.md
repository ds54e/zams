# Zams roadmap

The [v0.11.0 release notes](../CHANGELOG.md#0110---2026-12-21) record the
single-rate result. Later rows describe release gates. The
[450-case primitive matrix](pdk_qualification.md) has already passed, while
the public design and production workflow gates remain open.

## v0.11.0 to v1.0.0

| Version | Focus | Evidence or release gate |
| --- | --- | --- |
| **v0.11.0** | Single-rate FastSPICE and issue fixes | Measured **15.1×** on [B01](../README.md#benchmarks) at 6T. ADC codes matched ngspice at `0.0 LSB`. Waveforms matched at `0 ULP` across 1T, 6T, 12T and 20T. Resolved **16/16** open issues. |
| **v0.12.0** | Real foundry open-PDK qualification | Require 450/450 primitive cases and 270/270 public design cases against pinned `ngspice-47` with zero skips. Gate on `zams check` v2 and nightly differential fuzzing. |
| **v0.13.0** | Production incremental AMS | Ensure MX disk checkpoints restore the same limiter state as a cold run, add rolling checkpoints and qualify co-simulation wall time. B01 warm wall time must be ≤ 10% of cold with `0 ULP` difference. |
| **v0.14.0** | Production foundry transient adjoints | Support sparse transpose LU, adaptive stepping, BSIM4 and PSP103, and `.meas` crossings and integrals. Require relative error ≤ `1e-4` against finite differences. |
| **v0.15.0** | Asynchronous multi-rate FastSPICE I | Target **20×** on B01 (`≤ 29.57 s`) conditional on a profiler GO. Require ≥ 2× on the 50k-node benchmark. |
| **v0.16.0** | Large-scale SoC and spatial incremental simulation | Scale to 50k, 250k and 1M nodes. Limit recomputation to the dirty cone of affected channel-connected components (CCCs). |
| **v0.17.0** | Mixed-signal co-simulation | Introduce `RUNNER_V2` with four-state logic, `wreal`, `EEnet`, Verilator integration and unified `.fst` traces. |
| **v0.18.0** | Compact models, sizing and yield | Expand BSIM-CMG, HiCUM, VBIC, PSP103 and BSIM4 coverage. Add gradient-based sizing and high-sigma yield analysis. |
| **v0.19.0** | Differential fuzzing burn-in and diagnostics | Run ≥ 1M cases against ngspice-47, Xyce and VACASK, maintain a 100-case RF/HB/PSS regression suite and qualify `zams why`. Physical silicon shuttle validation is outside scope. |
| **v1.0.0** | Long-term stability contract | Freeze the CLI, JSON, Rust API, XWF2, XAMSCKP and RUNNER_V2 with zero new features. Require the full matrix with zero skips and 30–90 days with zero P0 or P1 issues. |

## v0.15.0 B01 profiler decision

The fastest single-rate reduced-Newton run took **39.18 s** against
`ngspice-47` KLU 1T at `591.49 s`. The v0.15.0 Go/No-Go decision depends
on profiling CCC activity on the real `b01_4conv.sp` deck. A GO requires
enough independent, inactive regions to justify asynchronous scheduling.
A No-Go leaves the 20× B01 target uncommitted.

Full-chip power-grid IR drop, a GPU sparse transient solver and a built-in
waveform viewer remain outside the core scope.
