# Zams

[![Public CI](https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main)](https://github.com/ds54e/zams/actions/workflows/public-ci.yml)
[![Release](https://img.shields.io/github/v/release/ds54e/zams?label=release&color=informational)](https://github.com/ds54e/zams/releases)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue)](LICENSE)

**Zams** is a fast, open-source circuit simulator for analog and mixed-signal design. Run SPICE and Spectre netlists, use [built-in BSIM4](docs/pdk.md#built-in-bsim4) or open-PDK models via OSDI, and co-simulate with SystemVerilog and Veryl.

## Why Zams

- **Built for heavy netlists.** Run post-layout circuits and designs with thousands of transistors on multiple cores.
- **Open-PDK support.** Simulate SKY130, GF180MCU and IHP SG13G2, with results checked against ngspice.
- **Analog meets digital.** Co-simulate SystemVerilog or Veryl controllers with transistor-level circuits.
- **Fits your workflow.** Draw in Xschem, view waveforms in GTKWave or Surfer, and run RF and Monte Carlo analyses.

## Release scope

Zams v0.42.0 is pre-1.0. CLI options, JSON schemas and runner protocols may change between releases. Pin the Zams version for automation.

The [v0.42.0 release notes](.github/release-notes/v0.42.0.md) cover 99 hardening and speedup lanes, including modal AC and Twiss noise, AMG DC and compiled OSDI scatter. [AC design sensitivity](docs/design-sensitivity.md) accepts `--source`, and `sim` accepts ngspice `.control` thread hints. Co-simulation separates startup from simulation deadlines and supports Celox 0.19.0.

## Benchmarks

**SKY130 11-bit SAR ADC** · 5 conversions (`976.5625 ns`) · AWS EC2 `c8a.2xlarge` · 8 threads per simulator

| Case | ngspice-47 | Zams | Speedup |
| --- | ---: | ---: | ---: |
| Full-RC (`ax` signoff) | 545.383 s | 55.628 s | **9.80×** |
| Full-RC (`mx` fast) | 545.383 s | 16.494 s | **33.06×** |
| C-only (`ax` signoff) | 359.525 s | 39.084 s | **9.20×** |
| C-only (`mx` fast) | 359.525 s | 16.242 s | **22.13×** |

Both presets match 5/5 ngspice ADC codes on each extraction. Full-RC maximum edge error is 6.52 ps with `ax` and 247.72 ps with `mx`. See the [three-run medians, cached baselines and waveform errors](docs/benchmarks.md#v0420-sky130-11-bit-sar-adc).

<a id="install"></a>

## Get Started

Follow the [installation guide](docs/cli.md#install) and run `zams --version`. Expect `zams 0.42.0`. To have an agent run your circuit, paste the following request.

> Read https://raw.githubusercontent.com/ds54e/zams/v0.42.0/llms.txt and its CLI guide, then install Zams and run it on my circuit.

<a id="cli-reference"></a>

## Documentation

[CLI](docs/cli.md) · [Netlists](docs/netlists.md) · [Analyses](docs/analyses.md) · [Open PDKs](docs/pdk.md) · [Co-simulation](docs/cosim.md) · [Integrations](docs/integrations.md) · [Limits](docs/limits.md) · [Contract](docs/contract-v1.md) · [Schemas](docs/schemas.md) · [Roadmap](docs/roadmap.md) · [Changelog](CHANGELOG.md)

Licensed under [Apache-2.0](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md)
