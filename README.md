# Zams

[![Public CI](https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main)](https://github.com/ds54e/zams/actions/workflows/public-ci.yml)
[![Release](https://img.shields.io/github/v/release/ds54e/zams?label=release&color=informational)](https://github.com/ds54e/zams/releases)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue)](LICENSE)

**Zams** is a fast, open-source analog and mixed-signal circuit simulator in a single executable. Run SPICE and Spectre netlists with open-PDK Verilog-A models via OSDI (SKY130, GF180MCU, IHP SG13G2). Co-simulate SystemVerilog and Veryl controllers alongside transistor circuits.

## Why Zams

- **10.4× faster than `ngspice-47` at equal threads** (`14.2×` vs 1T) on a SKY130 11-bit SAR ADC post-layout netlist, and **19.8× faster** on an 11k-transistor DC operating point — with `0.0 LSB` code agreement.
- **Open-PDK ready:** SKY130, GF180MCU and IHP SG13G2 via OSDI Verilog-A (`720/720` parity vs `ngspice-47`, `0` skips).
- **True mixed-signal co-simulation:** Drive transistor circuits directly from SystemVerilog or Veryl (`Xezim`, `Celox`, `Icarus`, `Verilator`) with `norton_net` analog/digital boundaries.
- **Fits existing workflows:** SPICE & Spectre netlists, Xschem `.raw` & Annotate OP, CACE, RF harmonic balance / P1dB / load-pull, PVT / Monte Carlo, and `.fst` export for GTKWave or Surfer.

## Benchmarks

**Zams `v0.15.2` ran the SAR ADC 10.41× faster than `ngspice-47` KLU at six threads each.**

| Workload | Zams `v0.15.2` | `ngspice-47` KLU | Speedup |
| --- | ---: | ---: | ---: |
| SKY130 11-bit SAR ADC PEX, **equal threads** (`6T`) | `mx` 6T · **41.54 s** | 6T · 432.36 s | **10.41×** |
| Same SAR ADC PEX, single-thread baseline (`1T`) | `mx` 6T · **41.54 s** | 1T · 591.49 s | **14.24×** |
| Same SAR ADC PEX, `--preset ax` (`12T` vs `1T`) | `ax` 12T · **105.68 s** | 1T · 591.49 s | **5.60×** |
| 16-bit multiplier DC operating point (11,228 MOS) | `1T` · **354.94 ms** | 7.028 s | **19.80×** |

*SAR ADC: external `b01_4conv.sp` on idle Intel Core i5-13500, all 5 codes `0.0 LSB`, `mx` relaxes stepping. Multiplier: `1T` median of 5 (ngspice threads unpinned). Open-PDK `v0.12.0`: `720/720` simulator parity (not silicon sign-off). Full tables & repro: [docs/benchmarks.md](docs/benchmarks.md).*

<a id="install"></a>
<a id="cli-reference"></a>
<a id="release-scope"></a>

## Get Started

Paste this to let your AI agent install and run Zams for your circuit:

> Read https://raw.githubusercontent.com/ds54e/zams/main/llms.txt and the linked task guide, then verify flags with `zams COMMAND --help` before running Zams.

**Downloads:** [Releases (`v0.15.2` / `zams 0.15.2`)](https://github.com/ds54e/zams/releases) · [Install & CLI](docs/cli.md#install)

## Documentation

[llms.txt](llms.txt) · [CLI & presets](docs/cli.md) · [Netlists](docs/netlists.md) · [Analyses & RF](docs/analyses.md) · [Open PDKs](docs/pdk.md) · [Xschem & CACE](docs/integrations.md) · [Co-simulation](docs/cosim.md) · [Limits](docs/limits.md) · [Benchmarks](docs/benchmarks.md) · [Roadmap](docs/roadmap.md) · [Changelog](CHANGELOG.md)

Licensed under [Apache-2.0](LICENSE) ([THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).
