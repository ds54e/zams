# Zams

[![Public CI](https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main)](https://github.com/ds54e/zams/actions/workflows/public-ci.yml)
[![Release](https://img.shields.io/github/v/release/ds54e/zams?label=release&color=informational)](https://github.com/ds54e/zams/releases)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue)](LICENSE)

**Zams** is a fast, open-source circuit simulator for analog and mixed-signal design. Run SPICE and Spectre netlists, use [built-in BSIM4](docs/pdk.md#built-in-bsim4) or open-PDK models via OSDI, and co-simulate with SystemVerilog and Veryl.

## Quickstart

[Install Zams](docs/cli.md#install), then run the built-in circuit (no files or model downloads required):

```sh
zams demo
```

Expect a 1 V divider output and about 0.63 V on the capacitor after 1 µs. Next, [simulate an RC deck and find its first crossing](docs/netlists.md#standalone-rc-example).

## Why Zams

- **Built for heavy netlists.** Run post-layout circuits with thousands of transistors on multiple cores.
- **Open-PDK ready.** Simulate SKY130, GF180MCU and IHP SG13G2, checked against ngspice.
- **Analog meets digital.** Co-simulate SystemVerilog or Veryl controllers with transistor-level circuits.
- **Fits your workflow.** Draw in Xschem, view waveforms in GTKWave or Surfer, and run RF, noise and Monte Carlo analyses.

## Benchmarks

**SKY130 11-bit SAR ADC (Full-RC)** · Zams v0.42.0 · 5 conversions (`976.5625 ns`) · AWS EC2 `c8a.2xlarge` · 8 threads per simulator

| Simulator | Time | Speedup | Max edge error |
| --- | ---: | ---: | ---: |
| ngspice-47 | 545.383 s | 1× | Reference |
| Zams `ax` (timing) | 55.628 s | **9.80×** | 6.52 ps |
| Zams `mx` (fast) | 16.494 s | **33.06×** | 247.72 ps |

Both presets match 5/5 ngspice ADC codes. See [docs/benchmarks.md](docs/benchmarks.md#v0420-sky130-11-bit-sar-adc) for three-run medians, C-only runs, `--preset vx`, cached baselines and waveform error methodology.

## Status & Links

<a id="release-scope"></a>Zams v0.62.0 is pre-1.0. CLI options, JSON schemas and runner protocols may change between releases; pin the version for automation. See the [release notes](.github/release-notes/v0.62.0.md) and [changelog](CHANGELOG.md).

- <a id="guides"></a>**AI agents & full technical docs:** start with [llms.txt](llms.txt) (or its [release copy](https://raw.githubusercontent.com/ds54e/zams/v0.62.0/llms.txt)) for the complete `docs/` index and invocation rules.
- **Contributing:** see [CONTRIBUTING.md](CONTRIBUTING.md) to report bugs or run local checks.

Licensed under [Apache-2.0](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md)
