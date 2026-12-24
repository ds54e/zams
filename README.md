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

Zams v0.33.0 is pre-1.0. CLI options, JSON schemas and runner protocols may change between releases. Pin the Zams version for automation.

## Benchmarks

Transient simulation with Zams v0.32.0 and ngspice-47 KLU on an Intel Core i5-13500, CPU only. Zams used 20 threads and ngspice used 8, so these are not equal-thread comparisons.

**2D RC-mesh PEX**: 35,344 nodes, 64 MOSFETs, 70,312 resistors and 70,500 capacitors. 20 ns at `reltol=1e-4`.

| Simulator | Wall time | Transient time | Wall speedup | Transient speedup | `v(inv_16)` RMSE |
| --- | ---: | ---: | ---: | ---: | ---: |
| ngspice-47 KLU, 8T | 139.88 s | 139.53 s | 1.00× | 1.00× | Reference |
| Zams `ax`, 20T | 20.08 s | 16.33 s | **6.97×** | **8.54×** | 0.002 mV |
| Zams `mx`, 20T | 11.08 s | 7.53 s | **12.62×** | **18.53×** | 0.013 mV |

**Full-RC extracted SKY130 11-bit SAR ADC**: 23,742 nodes and 606 BSIM4 OSDI devices. 200 ns with `ax --step-ladder on`.

| `reltol` | ngspice-47 KLU, 8T | Zams wall, 20T | Zams transient, 20T | Wall speedup | Transient speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| `1e-4` | 145.30 s | 68.45 s | 66.80 s | **2.12×** | **2.18×** |
| `1e-3` | 76.11 s | 48.09 s | 46.05 s | **1.58×** | **1.65×** |

Both ADC runs return the same output code as ngspice (947). At `reltol=1e-4`, the `v(dv)` edge differs by −4.82 ps and the RMSE is 1.154 mV.

The `mx` preset relaxes time stepping for speed. Results vary by circuit, and ngspice is still faster on some RC-only netlists. See the [test conditions and earlier results](docs/benchmarks.md) and the [sealed v0.6.0 report](docs/status.md).

<a id="install"></a>
<a id="cli-reference"></a>
<a id="release-scope"></a>

## Get Started

Paste this to let your AI agent install and run Zams for your circuit:

> Read https://raw.githubusercontent.com/ds54e/zams/main/llms.txt and its CLI guide, then install Zams and run it on my circuit.

## Documentation

[CLI](docs/cli.md) · [Netlists](docs/netlists.md) · [Analyses](docs/analyses.md) · [Open PDKs](docs/pdk.md) · [Co-simulation](docs/cosim.md) · [Integrations](docs/integrations.md) · [Limits](docs/limits.md) · [Contract](docs/contract-v1.md) · [Schemas](docs/schemas.md) · [Roadmap](docs/roadmap.md) · [Changelog](CHANGELOG.md)

Licensed under [Apache-2.0](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md)
