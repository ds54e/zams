<h1 align="center">Zams</h1>

<p align="center">
  <b>Zams — Zero-lock-in Analog and Mixed-Signal Simulator.</b><br>
  An open-source AMS simulator, written in Rust.<br>
  SPICE, RF, Verilog-A models via OSDI, and SystemVerilog co-simulation.
</p>

<p align="center">
  <a href="https://github.com/ds54e/zams/actions/workflows/public-ci.yml"><img src="https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main" alt="Public CI"></a>
  <a href="https://github.com/ds54e/zams/releases"><img src="https://img.shields.io/github/v/release/ds54e/zams?label=release&color=informational" alt="Release"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-Apache%202.0-blue" alt="License: Apache 2.0"></a>
</p>

<p align="center">
  <a href="#quick-start">Quick start</a> ·
  <a href="#linux-release-binaries">Install</a> ·
  <a href="#benchmarks-and-verification">Benchmarks</a> ·
  <a href="crates/zams-cli/examples/README.md">Examples</a> ·
  <a href="CHANGELOG.md">Changelog</a> ·
  <a href="https://github.com/ds54e/zams/discussions">Discussions</a> ·
  <a href="CONTRIBUTING.md">Contributing</a>
</p>

## Welcome to Zams

<table>
  <tr>
    <td width="50%" valign="top">
      <b>Single binary, open netlists</b><br>
      <ul>
        <li>Pure-Rust SPICE and Spectre front ends with <code>.op</code>, <code>.dc</code>, <code>.ac</code>, <code>.tran</code>, <code>.noise</code>, <code>.stb</code>, <code>.sens</code>, <code>.pz</code>, and <code>.sp</code></li>
        <li>LTRA/MTL transmission lines, <code>LAPLACE</code> filters, Touchstone <code>.s1p</code>–<code>.s16p</code>, and <code>XAMSCKP2</code> checkpoints</li>
      </ul>
    </td>
    <td width="50%" valign="top">
      <b>Open-PDK &amp; OSDI compact models</b><br>
      <ul>
        <li>Loads compiled Verilog-A models through OSDI <code>0.3</code>, <code>0.4</code>, and fail-closed <code>0.5</code></li>
        <li>Verified on IHP SG13G2 (PSP103) and SkyWater SKY130 (Berkeley BSIM4 4.8.3 ECL-2.0) via <code>zams pdk</code></li>
      </ul>
    </td>
  </tr>
  <tr>
    <td width="50%" valign="top">
      <b>RF, periodic &amp; variation</b><br>
      <ul>
        <li>Shooting (<code>pss</code>/<code>pac</code>/<code>pnoise</code>), Floquet stability, single/two-tone and autonomous harmonic balance, and envelope analysis</li>
        <li>Seeded Monte Carlo, PVT sweeps, adjoint mismatch (<code>dcmatch</code>–<code>hbmatch</code>), DSPF/SPEF parasitics, TICER RC reduction, and eye/CDR</li>
      </ul>
    </td>
    <td width="50%" valign="top">
      <b>Mixed-signal co-simulation</b><br>
      <ul>
        <li>Closed-loop analog/SystemVerilog co-simulation with Icarus Verilog (default) or Xezim (<code>--sv-backend xezim</code>)</li>
        <li>Analog islands, real-number/EEnet ports, VPI synchronization down to 1 fs, and <code>XWF2</code> / <code>FST</code> / <code>VCD</code> export</li>
      </ul>
    </td>
  </tr>
  <tr>
    <td width="50%" valign="top">
      <b>Deterministic &amp; fast</b><br>
      <ul>
        <li>Single-thread and 20-thread runs produce bit-identical (<code>0 ULP</code>) outputs across the 60-circuit open-PDK corpus</li>
        <li>BTF-block AMD ordering, sparse LU pivot reuse, and deterministic math kernels</li>
      </ul>
    </td>
    <td width="50%" valign="top">
      <b>Open &amp; verifiable</b><br>
      <ul>
        <li>SHA-256-sealed benchmark reports, offline release binary checksums, and pinned model provenance</li>
        <li>Apache-2.0 licensed with zero proprietary lock-in</li>
      </ul>
    </td>
  </tr>
</table>

## What's new in 0.4.3

- **OSDI 0.5 fail-closed loader**: Byte-strided `360 / 368 / 400 B` OSDI 0.5 and official `352 B` OSDI 0.4 descriptor support with `MODULEFLAG_ABSTIME` purity enforcement.
- **Solver & front-end throughput**: BTF-block AMD ordering, counting-sort CSC assembly, sparse LU cross-stage pivot reuse, zero-allocation DC/transient/AC scratch reuse, subcircuit `.include` caching, and shared immutable binned-model storage.
- **PDK & Verilog-AMS compatibility**: `.options maxord=1|2`, `.option savecurrents`, SPICE3 Level-3 geometric diode parameters, bare quoted `include "..."`, built-in `thermal` discipline, and named `branch` preservation in OpenVAF `.va` emission.

See the full [Changelog](CHANGELOG.md) for `v0.4.3` fixes and earlier releases.

## Quick start

Install a [prebuilt Linux binary](#linux-release-binaries) or build from source. No PDK or external simulator is required for the built-in analog examples:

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

- **vs `ngspice-47` KLU**: `40/40` foundry DC/transient circuits within `≤ 0.0183 mV` peak voltage error; single-thread Zams outperformed `ngspice-47` KLU on every SG13G2 (`> 1.16×`) and SKY130 (`≥ 1.30×`) circuit.
- **vs `VACASK 0.3.4`**: `41/41` circuits within `≤ 0.0309 mV` peak difference (`0` skipped); in the `v0.4.0` snapshot, Zams was faster on `7/41` and slower on `34/41` circuits (`0.08×–3.28×`).
- **Parallel determinism**: `60/60` bit-identical (`0 ULP`) across `1` and `20` threads.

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

The **Z** in **Zams** stands for **zero lock-in** — an independent, open-source analog and mixed-signal simulator in Rust built around automated regression and reference-oracle verification. Zams interfaces with and builds on open-source ecosystems including ngspice, VACASK, OpenVAF/OSDI, Icarus Verilog, Xezim, IHP SG13G2, SkyWater SKY130, and Rust (`rust-lang/libm`).

## License

Licensed under the [Apache License, Version 2.0](LICENSE). See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and `LICENSES/` for third-party attributions and interface headers.
