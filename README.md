<h1 align="center">Zams</h1>

<p align="center">
  <b>Zams — Zero-lock-in Analog and Mixed-Signal Simulator.</b><br>
  Pure-Rust SPICE, RF, Verilog-A (OSDI), and SystemVerilog co-simulation with bit-exact parallel determinism.
</p>

<p align="center">
  <a href="https://github.com/ds54e/zams/actions/workflows/public-ci.yml"><img src="https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main" alt="Public CI"></a>
  <a href="https://github.com/ds54e/zams/releases"><img src="https://img.shields.io/github/v/release/ds54e/zams?label=release&color=informational" alt="Release"></a>
  <a href="docs/status.md"><img src="https://img.shields.io/badge/open--PDK%20v0.4.0-60%2F60%20pass-brightgreen" alt="open-PDK v0.4.0: 60/60 pass"></a>
  <a href="CONTRIBUTING.md#run-a-focused-check"><img src="https://img.shields.io/badge/Rust-1.100.0-orange" alt="Rust 1.100.0"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-Apache%202.0-blue" alt="License: Apache 2.0"></a>
</p>

<p align="center">
  <a href="#quick-start">Quick start</a> ·
  <a href="#linux-release-binaries">Install</a> ·
  <a href="#benchmarks-and-verification">Benchmarks</a> ·
  <a href="crates/zams-cli/examples/README.md">Examples</a> ·
  <a href="docs/roadmap.md">Roadmap</a> ·
  <a href="CHANGELOG.md">Changelog</a> ·
  <a href="https://github.com/ds54e/zams/discussions">Discussions</a> ·
  <a href="CONTRIBUTING.md">Contributing</a>
</p>

## Welcome to Zams

<table>
  <tr>
    <td width="33%" valign="top">
      <b>Pure-Rust SPICE &amp; RF Core</b><br>
      DC, AC, transient, noise, stability, pole-zero, sensitivity, shooting, Floquet, and multi-tone harmonic balance in a single static binary.
    </td>
    <td width="33%" valign="top">
      <b>Open-PDK &amp; OSDI Compact Models</b><br>
      Loads compiled Verilog-A models via OSDI <code>0.3</code>, <code>0.4</code>, and fail-closed <code>0.5</code>, verified on IHP SG13G2 (PSP103) and SkyWater SKY130 (BSIM4 4.8.3 ECL-2.0).
    </td>
    <td width="33%" valign="top">
      <b>0-ULP Parallel Determinism</b><br>
      Single-thread and 20-thread runs produce bit-identical (<code>0 ULP</code>) outputs across the 60-circuit open-PDK corpus using deterministic math kernels.
    </td>
  </tr>
  <tr>
    <td width="33%" valign="top">
      <b>Mixed-Signal Co-Simulation</b><br>
      Closed-loop analog/SystemVerilog co-simulation with Icarus Verilog (default) or Xezim (<code>--sv-backend xezim</code>), VPI sync down to 1 fs, and FST/XWF2 output.
    </td>
    <td width="33%" valign="top">
      <b>Variation &amp; Post-Layout PEX</b><br>
      Seeded Monte Carlo, PVT sweeps, adjoint mismatch (<code>dcmatch</code>..<code>hbmatch</code>), IEEE 1481 SPEF/DSPF parasitics, TICER RC reduction, and NRZ eye/CDR analysis.
    </td>
    <td width="33%" valign="top">
      <b>Auditable &amp; Reproducible</b><br>
      SHA-256-sealed benchmark reports, offline release binary checksums, pinned model provenance, and zero proprietary license lock-in.
    </td>
  </tr>
</table>

## What's new in 0.4.3

- **OSDI 0.5 fail-closed loader**: Byte-strided `360 / 368 / 400 B` OSDI 0.5 and official `352 B` OSDI 0.4 descriptor support with `MODULEFLAG_ABSTIME` purity enforcement.
- **Solver & front-end throughput**: BTF-block AMD ordering, counting-sort CSC assembly, sparse LU cross-stage pivot reuse, zero-allocation DC/transient/AC scratch reuse, subcircuit `.include` caching, and shared immutable binned-model storage.
- **PDK & Verilog-AMS compatibility**: `.options maxord=1|2`, `.option savecurrents`, SPICE3 Level-3 geometric diode parameters, bare quoted `include "..."`, built-in `thermal` discipline, and named `branch` preservation in OpenVAF `.va` emission.

See the full [Changelog](CHANGELOG.md) for `v0.4.3` fixes and earlier releases.

## What Zams does

| Domain | Capabilities |
| --- | --- |
| **DC, AC & Small Signal** | `.op`, `.dc` (linear, decade, list), `.ac`, `.xf`, `.noise`, `.stb` loop-gain/margins, `.sens` adjoint sensitivities, `.pz` pole-zero extraction, `.sp` S-parameters and mixed-mode `S_mm` (Touchstone `.s1p`–`.s16p`). |
| **Transient & Checkpoints** | Adaptive `.tran` integration, `.meas` (`FIND`, `WHEN`, `DERIV`), `XAMSCKP2` save/restart checkpoints, and `XWF2` / `FST` / `VCD` waveform output. |
| **RF & Periodic** | Shooting `pss`/`pac`/`pnoise`, `floquet` periodic stability, single/two-tone and autonomous `hb`/`hbac`/`hbxf`/`hbnoise`/`pxf`, envelope analysis, and `rf --engine hb` (compression, IIP3, NF). |
| **Variation & Design Exploration** | `mc`, `pvt`, Spectre `statistics` (`process`/`mismatch`/`correlate`/`truncate`), `dcmatch`/`acmatch`/`tranmatch`/`stbmatch`/`hbmatch`, `gm-id`, `why`, `ledger`, `multiverse`, `rerun`, `forall`, `prove`, `margin`, `rescue`, `dbeta`. |
| **Models, Lines & Parasitcs** | SPICE/Spectre front ends, OSDI `0.3/0.4/0.5`, `pdk install\|doctor`, `check-bin`, LTRA/MTL transmission lines, `LAPLACE` filters, DSPF/SPEF parasitics, `rc --reduce` (TICER), and `wave eye` / `--cdr pll`. |
| **Mixed-Signal Co-Simulation** | `cosim` with Icarus Verilog or `--sv-backend xezim`, analog islands, real-number/EEnet ports, VPI synchronization down to 1 fs, and ADC/jitter/power measurements. |

## Quick start

Install a [prebuilt Linux binary](#linux-release-binaries) or build from source with Rust 1.100.0. No PDK or external simulator is required for the built-in analog examples:

```sh
cargo build --release --locked
./target/release/zams --version  # zams 0.4.3
./target/release/zams dc --netlist crates/zams-cli/examples/divider.sp --probe 'v(out)'
./target/release/zams floquet --netlist crates/zams-cli/examples/floquet_rc.sp --period 1n --seam x3,x0 --cells 4
```

The `floquet` run prints a CSV header and 16 rows (all negative growth rates) for a four-tile RC ring in under a second.

For a PDK-less **3-bit SAR co-simulation**, install Icarus Verilog (`iverilog` and `vvp` on `PATH`). The bundled controller drives a weighted DAC, samples the analog comparator, and prints **`SAR code 101`**:

```sh
./target/release/zams cosim --netlist crates/zams-cli/tests/cosim/sar.cir \
  --sv crates/zams-cli/tests/cosim/sar.sv --top sar \
  --connect crates/zams-cli/tests/cosim/map.json
```

The run writes `cosim.xwf2` and `cosim.events`. Icarus is the default SV backend; select Xezim with `--sv-backend xezim`. To install `zams` on your Cargo binary path, run `cargo install --locked --path crates/zams-cli`.

## Linux release binaries

Prebuilt `x86_64` and `aarch64` Linux archives with `SHA256SUMS` are published on the [v0.4.3 release](https://github.com/ds54e/zams/releases/tag/v0.4.3):

```bash
set -euo pipefail
tag=v0.4.3
asset="zams-$tag-linux-$(uname -m).tar.gz"
awk -v file="$asset" '$2 == file {print $1 "  " file}' SHA256SUMS | sha256sum --check --strict -
tar -xzf "$asset" zams
install -Dm755 zams "$HOME/.local/bin/zams"
"$HOME/.local/bin/zams" --version
```

In GitHub Actions, use the [setup-zams action](.github/actions/setup-zams/action.yml):

```yaml
steps:
  - uses: ds54e/zams/.github/actions/setup-zams@v0.4.3
    with:
      version: v0.4.3
  - run: zams --version
```

## Benchmarks and verification

The SHA-256-sealed [benchmark report](docs/status.md) (`docs/status.md`, `docs/status.json`, `docs/timings.json`, `docs/status.sha256`, generated on `2026-12-13` at **`v0.4.0`**) compares Zams against both **`ngspice-47` KLU** and **`VACASK 0.3.4`** across 60 unmodified open-PDK circuits (30 IHP SG13G2 PSP103 + 30 SkyWater SKY130 BSIM4 4.8.3 ECL-2.0):

- **Accuracy**: `40/40` foundry DC/transient circuits within `≤ 0.0183 mV` peak voltage error vs `ngspice-47` KLU (`41/41` within `≤ 0.0309 mV` vs `VACASK 0.3.4`, `0` skipped).
- **Determinism**: `60/60` bit-identical (`0 ULP`) across `1` and `20` threads.
- **Throughput (`1T`)**: Every SG13G2 (`> 1.16×`) and SKY130 (`≥ 1.30×`) DC/transient circuit in the sealed snapshot outperformed `ngspice-47` KLU at 1 thread.

Verify the published seal offline with `./scripts/zams-bench.sh --verify`, or run a fresh measurement against a local [two-kit certification bundle](crates/zams-cli/tests/silicon_corpus/README.md) with `ZAMS_OSDI_DIR` set. These benchmarks compare simulators using open PDK models and contain no measured silicon data; see [Simulation limits](docs/limits.md).

## Release scope

| Maturity | Workflows | What to expect |
| --- | --- | --- |
| **stable-candidate** | `op`, `dc`, `ac`, `tran`, `noise`, `stb`, `sens`, `sp`, `pz`, `gm-id`, `pdk install\|doctor`, `check-bin`, `wave` (`XWF2`), `rc --reduce`, `mc`/`pvt`/`*match`, Floquet RC, and Icarus SAR co-simulation | Regression-tested on Public CI and the 60-circuit open-PDK corpus with `{1, 20}`-thread `0 ULP` repeatability. |
| **experimental** | Two-tone and autonomous `hb`/`pac`/`pxf`/`pnoise`/`floquet`, envelope analysis, `why`, `ledger`, `multiverse`, `rerun`, `forall`, `prove`, `margin`, `rescue`, `dbeta`, and OSDI 0.5 modules | Check convergence against a simpler reference before relying on a new model or operating range. |
| **experimental** | VPI synchronization at 1 fs, multi-island co-simulation, real-number and EEnet ports, cross-backend restore, and FST export | Pin the simulator version and retain the XWF2 recording and event log for comparison. |

## Documentation

| Guide | Purpose |
| --- | --- |
| [Examples index](crates/zams-cli/examples/README.md) | Runnable analog, RF, transmission-line, SPEF, and SAR co-simulation commands |
| [SPICE and Spectre guide](crates/zams-cli/examples/spice-front.md) | Supported netlist syntax, terminal order, `.meas`, and Spectre statistics |
| [Co-simulation guide](crates/zams-cli/examples/cosim.md) | Pin maps, Verilog-AMS `connectrules`, VPI 1 fs sync, and FST replay |
| [Simulation limits](docs/limits.md) | Benchmark scope, OSDI 0.5 fail-closed boundaries, and offline XWF2 replay notes |
| [Provenance](docs/provenance.md) | Pinned compact-model inputs and `ZAMS_OSDI_DIR` certification bundle layout |
| [Roadmap](docs/roadmap.md) | Planned `v0.4.4` and `v0.5.0` goals |
| [Contributing](CONTRIBUTING.md) & [Security](SECURITY.md) | Focused local checks (`./scripts/check_docs.sh`, `cargo test`) and private vulnerability reporting |

## Support

- **Questions, RFCs, and benchmark methodology**: [GitHub Discussions](https://github.com/ds54e/zams/discussions)
- **Reproducible bugs and numerical regressions**: [GitHub Issues](https://github.com/ds54e/zams/issues)

## Background

The **Z** in **Zams** stands for **zero lock-in** — an independent, open-source analog and mixed-signal simulator built in Rust so circuit designers, researchers, and open-PDK toolchains can verify silicon-grade netlists without proprietary licensing barriers. Portions of Zams's implementation, test suites, and documentation are developed with AI coding assistance under human review and automated numerical/determinism verification.

## Acknowledgements

- **[Xezim](https://github.com/aionhw/xezim)** — an independent Rust SystemVerilog simulator supported via `--sv-backend xezim`, and the inspiration for this README layout.
- **ngspice**, **VACASK**, **OpenVAF / OSDI**, **Icarus Verilog**, **Verilator / GTKWave FST**, the **IHP SG13G2** and **SkyWater SKY130** open-PDK communities, and the **Rust** ecosystem (`rust-lang/libm`).

## License

Licensed under the [Apache License, Version 2.0](LICENSE). See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and `LICENSES/` for third-party attributions and interface headers.
