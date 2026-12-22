# Zams roadmap

The v0.x milestones below describe release goals. See the
[changelog](../CHANGELOG.md) for shipped features. Zams earns v1.0.0 when
it meets the [graduation criteria](#v100-graduation-criteria).

## v0.12.0 Open-PDK parity and CLI

- Match `ngspice-47` on the [primitive and public design cases](pdk_qualification.md)
  with zero skips (**450 + 270 = 720/720**).
- Streamline the interface to a 17-command CLI. Add `zams check` v2,
  evaluate Monte Carlo specifications with `zams mc --spec` and record
  waveforms in `.zwf`.
- Bundle Xezim as [`zams-xezim` on Linux](cosim.md), provide a
  [drop-in simulator for Xschem and IIC-OSIC-TOOLS](integrations/xschem.md),
  and ship native Windows `zams.exe` + `zams-celox-cosim.exe` (with **WSL2 Ubuntu 24.04**
  recommended on Windows for Xschem and bundled `zams-xezim`).

## v0.13.0 Mixed-signal co-simulation

Use `RUNNER_V2` to unify Veryl and SystemVerilog (SV) in one runner.
Preserve four-state logic (`0/1/X/Z`) and provide bit-exact transfers of
`wreal` and `real`. Support native `norton_net` resolution and preserve hierarchy
in scoped `.fst` traces.

## v0.14.0 Real-circuit open-PDK corpus I

- Qualify real designs from SKY130, GF180MCU, IHP SG13G2, ISHI-kai
  OpenRule1um and Tiny Tapeout.
- Make `zams pdk install` work without Python and publish reproducible
  prebuilt OSDI archives for BSIM4, PSP103 and BSIM3v3.
- Write SPICE3 `.raw` files for every analysis.

## v0.15.0 Characterization and PVT sweeps

Sweep process, voltage and temperature with `--corner`, `--temp` and `--set`.
Enforce a yield threshold with `--min-yield` and provide CACE templates.
Reuse one DC operating point (DCOP) across analyses with `0 ULP` difference
from independent solves. [`cosim --incremental`](incremental_ams.md) now reuses a coupled checkpoint.

<a id="v0150-b01-profiler-decision"></a>

See the [benchmark results](../README.md#benchmarks) for the earlier
profiling proposal.

## v0.16.0 RF and BiCMOS qualification

Compare LNA, VCO and PLL circuits against `ngspice-47` and Xyce harmonic
balance (HB). Qualify IHP SG13G2 SiGe HBTs with VBIC level 9. Exercise
generic HiCUM/L2 models separately from SG13G2 qualification.

## v0.17.0 Post-layout scale

Measure accuracy, runtime and memory use on real post-layout netlists
with 50k–250k nodes after parasitic extraction (PEX).

## v0.18.0 Digital and mixed-signal scale

Use a clean-room implementation of the `c6288` 16×16 multiplier as a
reproducible scaling benchmark. Check products against integer arithmetic
before comparing runtime and memory use.

## v1.0.0 Graduation criteria

All four conditions must hold before graduation.

1. Three consecutive minor releases preserve compatibility across the CLI,
   exit codes, `zams.result/1`, `.zwf` and `RUNNER_V2`.
2. The full real-circuit corpus passes with zero skips.
3. There are zero open P0 or P1 bugs.
4. Independent external users have adopted Zams in their own workflows.

Internal Rust APIs, on-disk checkpoints and experimental RF features
can continue to evolve after v1.0.0.
