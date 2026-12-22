# Zams roadmap

Shipped milestones through `v0.15.2` are recorded in [CHANGELOG.md](../CHANGELOG.md). The items below describe upcoming `v0.x` goals and the [v1.0.0 graduation criteria](#v100-graduation-criteria).

<a id="v0150-b01-profiler-decision"></a>

*Historical note:* further multi-rate FastSPICE work beyond single-rate `--preset mx` is not currently scheduled; see [README Benchmarks](../README.md#benchmarks) for current `v0.15.2` measurements.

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
