# Zams

[![Public CI](https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main)](https://github.com/ds54e/zams/actions/workflows/public-ci.yml)
[![Release](https://img.shields.io/github/v/release/ds54e/zams?label=release&color=informational)](https://github.com/ds54e/zams/releases)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue)](LICENSE)

**Zams** is a fast, open-source circuit simulator for analog and mixed-signal design. Run SPICE and Spectre netlists with open-PDK models via OSDI, and co-simulate with SystemVerilog and Veryl.

## Why Zams

- **Built for heavy netlists.** Run post-layout circuits and designs with thousands of transistors on multiple cores.
- **Open-PDK support.** Simulate SKY130, GF180MCU and IHP SG13G2, with results checked against ngspice.
- **Analog meets digital.** Co-simulate SystemVerilog or Veryl controllers with transistor-level circuits.
- **Fits your workflow.** Draw in Xschem, view waveforms in GTKWave or Surfer, and run RF and Monte Carlo analyses.

Zams v0.37.0 is pre-1.0. CLI options, JSON schemas and runner protocols may change between releases. Pin the Zams version for automation.

## Benchmarks

**SKY130 11-bit SAR ADC**, 5 conversions (`976.5625 ns`) for both Full-RC and C-only, on AWS EC2 `c8a.2xlarge` (AMD EPYC Zen 5, 8 threads, CPU only; median of 3 unprofiled runs). Full-RC ngspice was freshly measured in 3 runs; C-only reuses 2 ngspice runs from v0.35.0 on the same instance type.

| Case | ngspice-47 | Zams | Speedup |
| --- | ---: | ---: | ---: |
| Full-RC (`ax` signoff) | 545.38 s | 69.85 s | **7.81×** |
| Full-RC (`mx` fast) | 545.38 s | 32.48 s | **16.79×** |
| C-only (`ax` signoff) | 359.53 s | 50.40 s | **7.13×** |
| C-only (`mx` fast) | 359.53 s | 22.01 s | **16.34×** |

All runs match all 5/5 ngspice ADC codes: `[947, 1097, 1243, 1383, 1512]` on Full-RC and `[951, 1093, 1231, 1364, 1487]` on C-only.
`ax` runs at `reltol=1e-4` (max 6.52 ps edge, 2.42 mV RMSE on Full-RC); `mx` uses `reltol >= 2.5e-4`, liberal LTE, and 10 GHz TICER (max 259 ps edge on Full-RC) for faster functional runs. See [docs/benchmarks.md](docs/benchmarks.md) for full metrics and methodology.

<a id="install"></a>
<a id="cli-reference"></a>
<a id="release-scope"></a>

## Get Started

Paste this to let your AI agent install and run Zams for your circuit:

> Read https://raw.githubusercontent.com/ds54e/zams/main/llms.txt and its CLI guide, then install Zams and run it on my circuit.

## Documentation

[CLI](docs/cli.md) · [Netlists](docs/netlists.md) · [Analyses](docs/analyses.md) · [Open PDKs](docs/pdk.md) · [Co-simulation](docs/cosim.md) · [Integrations](docs/integrations.md) · [Limits](docs/limits.md) · [Contract](docs/contract-v1.md) · [Schemas](docs/schemas.md) · [Roadmap](docs/roadmap.md) · [Changelog](CHANGELOG.md)

Licensed under [Apache-2.0](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md)
