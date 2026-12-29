# Zams

[![Public CI](https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main)](https://github.com/ds54e/zams/actions/workflows/public-ci.yml)
[![Release](https://img.shields.io/github/v/release/ds54e/zams?label=release&color=informational)](https://github.com/ds54e/zams/releases)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue)](LICENSE)

**Zams** is a fast, open-source circuit simulator for analog and mixed-signal design. Run SPICE and Spectre netlists, use [built-in BSIM4](docs/pdk.md#built-in-bsim4) or open-PDK models via OSDI, and co-simulate with SystemVerilog and Veryl.

## Quickstart

[Install Zams](docs/cli.md#install), then run the built-in circuit. It needs no files or model downloads.

```sh
zams demo
```

Look for a 1 V divider output and about 0.63 V on the capacitor after 1 µs. Next, [simulate an RC deck and find its first crossing](docs/netlists.md#standalone-rc-example).

## Why Zams

- **Built for heavy netlists.** Run post-layout circuits and designs with thousands of transistors on multiple cores.
- **Open-PDK support.** Simulate SKY130, GF180MCU and IHP SG13G2, with results checked against ngspice.
- **Analog meets digital.** Co-simulate SystemVerilog or Veryl controllers with transistor-level circuits.
- **Fits your workflow.** Draw in Xschem, view waveforms in GTKWave or Surfer, and run RF and Monte Carlo analyses.

## Release scope

Zams v0.63.0 is pre-1.0. CLI options, JSON schemas and runner protocols may change between releases. Pin the Zams version for automation.

Use [`--preset vx`](docs/cli.md#presets-and-accuracy) to skip idle OSDI devices while conserving charge. On a 23.7k-node full-RC SKY130 SAR (standard BSIM4 OSDI, 8 threads, [raw data](docs/benchmarks-v0580-vx.json)), `vx` ran 1.589× as fast as `mx` and matched all five codes. The largest crossing shift was 68.6 ps. Check critical edges against `cx`.

[Optimize across corners](docs/cli.md#sizing-edits-and-rpc), compare SPEF revisions, characterize CMOS cells or [sweep cloned C and Python sessions](tools/zams-capi/README.md#clone-sessions-and-sweep-in-parallel). See the [release notes](.github/release-notes/v0.63.0.md) for measurements and limits and the [changelog](CHANGELOG.md) for release history.

## Benchmarks

**SKY130 11-bit SAR ADC** · Zams v0.42.0 · 5 conversions (`976.5625 ns`) · AWS EC2 `c8a.2xlarge` · 8 threads per simulator

| Case | ngspice-47 | Zams | Speedup |
| --- | ---: | ---: | ---: |
| Full-RC (`ax` signoff) | 545.383 s | 55.628 s | **9.80×** |
| Full-RC (`mx` fast) | 545.383 s | 16.494 s | **33.06×** |
| C-only (`ax` signoff) | 359.525 s | 39.084 s | **9.20×** |
| C-only (`mx` fast) | 359.525 s | 16.242 s | **22.13×** |

Both presets match 5/5 ngspice ADC codes on each extraction. Full-RC maximum edge error is 6.52 ps with `ax` and 247.72 ps with `mx`. See the [three-run medians, cached baselines and waveform errors](docs/benchmarks.md#v0420-sky130-11-bit-sar-adc).

## Guides

- [CLI](docs/cli.md) and [checks](docs/checks.md) — Install Zams, run decks, check results and query waveforms.
- [Netlists](docs/netlists.md) and [sweeps](docs/sweeps.md) — Write SPICE or Spectre, measure signals, extract RC and restart transients.
- [Analyses](docs/analyses.md) and [RF](docs/rf.md) — Run DC, AC and yield studies, characterize cells and measure eyes.
- [Sensitivity](docs/sensitivity.md) — Differentiate shared parameters, rank wires and replay transient adjoints.
- [Oscillators](docs/oscillators.md) — Check startup, trim frequency and measure phase noise or jitter.
- [Power converters](docs/pmic.md) — Measure switching stability, loop gain and PMIC limits.
- [EM and IR drop](docs/emir.md) — Check wire current, supply drop and self-heating.
- [Timing paths](docs/sta-paths.md) — Verify frozen OpenSTA paths and write SDF.
- [Reliability](docs/reliability.md) — Estimate rare failures, check assertions and model aging.
- [Models and PDKs](docs/pdk.md) — Use built-in BSIM4, export passive RC or stage and qualify a kit.
- [Co-simulation](docs/cosim.md) — Connect HDL, map pins, choose a runner and restore a run.
- [Co-simulation checks](docs/cosim-checks.md) — Set timing limits, observe RTL, inspect supply rails and sample AC or loop gain.
- [Integrations](docs/integrations.md) — Run SPICE from C or Python and use Xschem, CACE, GTKWave or Surfer.

## Reference

- [CLI and data contract](docs/contract.md) — Look up exit codes, JSON versions, waveforms and the runner protocol.
- [Schemas](docs/schemas.md) — Build study plans, grade corners and interpret JSON reports.
- [Limits](docs/limits.md) — Diagnose errors and check model, solver or platform restrictions.

## Project & Evidence

- [Benchmarks](docs/benchmarks.md) — Cite current measurements, methodology and sealed reports.
- [Benchmark history](docs/benchmarks-history.md) — Compare earlier SAR ADC runs, profiles and waveform errors.
- [Verification](docs/verification.md) — Compare solver traces and verify Linux releases and OSDI archives.
- [Roadmap](docs/roadmap.md) — Review planned work and promotion criteria.

## Working with Zams

For an agent, start with [llms.txt](llms.txt) or its [release copy](https://raw.githubusercontent.com/ds54e/zams/v0.63.0/llms.txt).
See [Contributing](CONTRIBUTING.md) to report a problem or run the checks.

Licensed under [Apache-2.0](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md)
