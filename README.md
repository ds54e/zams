# Zams

[![Public CI](https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main)](https://github.com/ds54e/zams/actions/workflows/public-ci.yml)

Zams is an open-source (Apache-2.0) circuit simulator for analog and mixed-signal design, written in Rust as a single offline binary. It complements ngspice (used as reference) by running subsets of SPICE and Spectre, providing a built-in BSIM4 model, loading compiled Verilog-A compact models through OSDI, and co-simulating with SystemVerilog and Veryl.

## Quickstart

In a new, empty directory on Linux `x86_64`, download Zams and run the built-in demo (no input files or PDK required):

```sh
curl -fsSLO https://github.com/ds54e/zams/releases/download/v0.66.0/zams-v0.66.0-linux-x86_64.tar.gz &&
tar -xzf zams-v0.66.0-linux-x86_64.tar.gz zams &&
./zams demo
```

```text
Zams demo · Voltage divider (2 V, equal resistors) and RC transient (τ = 1 μs)
op  1 point
  .meas divider_v = 1.00000000e0
tran  501 points
  .meas rc_at_1us_v = 6.31936796e-1
  .meas rc_final_v = 9.93258962e-1
```

SHA-256 verification, Linux `aarch64`, macOS, Windows and Cargo builds: [Install guide](docs/cli.md#install). Next: [run an RC deck](docs/netlists.md#standalone-rc-example).

## What it supports

| Area | Support |
| --- | --- |
| Netlists | SPICE and Spectre subsets; batch `.control`; JSON (`--json`) and ZWF/FST/RAW/NumPy outputs |
| Models | Built-in quasi-static BSIM4.8.3 (levels 14 and 54); compiled Verilog-A compact models via OSDI |
| Open PDKs | SKY130, GF180MCU and IHP SG13G2 (user-supplied model cards and OSDI libraries; see [PDKs](docs/pdk.md)) |
| Analyses | OP, DC, AC, transient, noise, S-parameters, PSS, PNOISE, HB, STB, Monte Carlo, adjoint sensitivity |
| Co-simulation | SystemVerilog (Xezim, Icarus Verilog, Verilator) and Veryl (Veryl, Celox) with transistor-level circuits |
| Integrations | Xschem, CACE, GTKWave, Surfer, plus a C99 API (`libzams`) and Python wrapper (`pyzams`) |

## Benchmarks

SKY130 11-bit SAR ADC (Full-RC: 23,742 nodes, 606 BSIM4 OSDI devices; 5 conversions over `976.5625 ns`; AWS EC2 `c8a.2xlarge`; 8 threads per simulator). Measured with Zams v0.42.0 (3-run medians) against cached ngspice-47 KLU baselines (3 Full-RC runs, 2 C-only runs); not re-measured since v0.42.0.

| Extraction | Simulator (8T) | Wall | vs ngspice | Max edge Δ / RMSE |
| --- | --- | ---: | ---: | ---: |
| Full-RC | ngspice-47 KLU (`reltol=1e-4`) | 545.38 s | 1.0× | reference |
| Full-RC | Zams `ax` (`reltol=1e-4`) | 55.63 s | 9.8× | 6.52 ps / 2.425 mV |
| Full-RC | Zams `mx` (`reltol ≥ 2.5e-4`, 10 GHz TICER) | 16.49 s | 33.1× | 247.72 ps / 45.481 mV |
| C-only | ngspice-47 KLU (`reltol=1e-4`) | 359.53 s | 1.0× | reference |
| C-only | Zams `ax` (`reltol=1e-4`) | 39.08 s | 9.2× | 10.34 ps / 2.385 mV |
| C-only | Zams `mx` (`reltol ≥ 2.5e-4`, 10 GHz TICER) | 16.24 s | 22.1× | 258.83 ps / 46.058 mV |

All Zams runs matched 5/5 ngspice ADC codes. `mx` loosens tolerances and applies RC reduction, so its speedups are not equal-accuracy comparisons. Δ and RMSE measure `v(dv)` difference from ngspice, not silicon error. This is one circuit; speedups on other circuits will differ. See [full methodology, run spread and history](docs/benchmarks.md#v0420-sky130-11-bit-sar-adc).

## Limits

- **Pre-1.0, best-effort maintenance (no SLA):** CLI flags, JSON schemas and runner protocols may change between releases; pin Zams v0.66.0 for automation.
- **Checked against ngspice, not silicon:** Comparisons check agreement with ngspice-47 on selected circuits, not foundry qualification or tapeout verification.
- **Model and OSDI boundaries:** Built-in BSIM4.8.3 excludes device noise and parameter sensitivities (use `bsim4_ecl.osdi`; see [Open PDKs](docs/pdk.md)). OSDI libraries run as native in-process code — load only trusted builds ([SECURITY.md](SECURITY.md)).
- **Preset and determinism scope:** `mx` loosens tolerances and applies RC reduction (do not use for tight edge timing; unsupported for checkpointed adjoints). Bitwise-identical results across thread counts (`zams cert`) hold only for the same host, Zams binary and OSDI build.
- **Solver and dialect limits:** SPICE, Spectre and typed Verilog-AMS coverage is partial, and large sparse LU solves are subject to storage budgets — see [Simulation limits](docs/limits.md).

## Documentation

- [Documentation index](docs/README.md) — full task index for analyses, RF, co-simulation, PDKs, benchmarks and schemas
- [CLI reference & install](docs/cli.md) · [Open PDKs & models](docs/pdk.md) · [Benchmarks](docs/benchmarks.md) · [Limits](docs/limits.md)
- [Release notes](.github/release-notes/v0.66.0.md) · [Changelog](CHANGELOG.md) · [Contributing](CONTRIBUTING.md) · [Security](SECURITY.md) · [Notices](THIRD_PARTY_NOTICES.md) · [Apache-2.0](LICENSE)
