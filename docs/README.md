# Zams Documentation

Run `zams <cmd> --help` for flags on any command, or inspect the offline transcript in [cli-help.txt](cli-help.txt).

## Guides

- [CLI](cli.md) and [checks](checks.md) — Install Zams, run decks, check results and query waveforms.
- [Netlists](netlists.md) and [sweeps](sweeps.md) — Write SPICE or Spectre, measure signals, extract RC and restart transients.
- [Analyses](analyses.md) and [RF](rf.md) — Run DC, AC and yield studies, characterize cells and measure eyes.
- [Sensitivity](sensitivity.md) — Differentiate shared parameters, rank wires and replay transient adjoints.
- [Oscillators](oscillators.md) — Check startup, trim frequency and measure phase noise or jitter.
- [Power converters](pmic.md) — Measure switching stability, loop gain and PMIC limits.
- [EM and IR drop](emir.md) — Check wire current, supply drop and self-heating.
- [Timing paths](sta-paths.md) — Verify frozen OpenSTA paths and write SDF.
- [Reliability](reliability.md) — Estimate rare failures, check assertions and model aging.
- [Models and PDKs](pdk.md) — Use built-in BSIM4, export passive RC or stage and qualify a kit.
- [Co-simulation](cosim.md) — Connect HDL, map pins, choose a runner and restore a run.
- [Co-simulation checks](cosim-checks.md) — Set timing limits, observe RTL, inspect supply rails and sample AC or loop gain.
- [Integrations](integrations.md) — Use Xschem, CACE, GTKWave or Surfer with Zams.

## Reference

- [CLI and data contract](contract.md) — Look up exit codes, JSON versions, waveforms and the runner protocol.
- [Schemas](schemas.md) — Build study plans, grade corners and interpret JSON reports.
- [Limits](limits.md) — Diagnose errors and check model, solver or platform restrictions.

## Project & Evidence

- [Benchmarks](benchmarks.md) — Cite current measurements, methodology and sealed reports.
- [Benchmark history](benchmarks-history.md) — Compare earlier SAR ADC runs, profiles and waveform errors.
- [Verification](verification.md) — Compare solver traces and verify Linux releases and OSDI archives.
- [Roadmap](roadmap.md) — Review planned work and promotion criteria.

## Libraries and examples

- [Legacy C99 and Python clients for an external `libzams` ABI 2 library](../tools/zams-capi/README.md)
- [Standalone examples and characterization guides](../crates/zams-cli/examples/README.md)
