# Zams

**v0.4.3 · verified on Linux x86_64 and aarch64 with Rust 1.100.0**

Zams is a pure-Rust SPICE solver for analog, RF, and mixed-signal circuits. It runs SPICE and Spectre netlists directly, loads Verilog-A compact models through OSDI `0.3 / 0.4 / 0.5`, and closes feedback loops with SystemVerilog controllers.

[Discussions](https://github.com/ds54e/zams/discussions) · [Releases](https://github.com/ds54e/zams/releases) · [Changelog](CHANGELOG.md) · [Benchmarks](docs/status.md) · [Roadmap](docs/roadmap.md) · [Limits](docs/limits.md) · [Examples](crates/zams-cli/examples/README.md) · [Contributing](CONTRIBUTING.md) · [Security](SECURITY.md)

## Quick Start

Install the prebuilt Linux binary (below) or build from source. No PDK, compact-model library, or external simulator is required for the built-in analog examples:

```sh
cargo build --release --locked
./target/release/zams --version  # zams 0.4.3
./target/release/zams dc --netlist crates/zams-cli/examples/divider.sp --probe 'v(out)'
./target/release/zams floquet --netlist crates/zams-cli/examples/floquet_rc.sp --period 1n --seam x3,x0 --cells 4
```

The `floquet` run computes all 16 Floquet multipliers of a four-tile RC ring in under a second; the negative growth rates show that perturbations decay.

For a PDK-less **3-bit SAR co-simulation**, install Icarus Verilog so `iverilog` and `vvp` are on your `PATH`. The bundled controller drives a weighted DAC, samples the analog comparator, and prints **`SAR code 101`**:

```sh
./target/release/zams cosim --netlist crates/zams-cli/tests/cosim/sar.cir \
  --sv crates/zams-cli/tests/cosim/sar.sv --top sar \
  --connect crates/zams-cli/tests/cosim/map.json
```

The run writes `cosim.xwf2` and `cosim.events`. For another run, choose fresh paths with `--wave-out` and `--event-log`. Icarus is the default SV backend; select Xezim with `--sv-backend xezim`. [Co-simulation guide and pin map](crates/zams-cli/examples/cosim.md)

To install `zams` on your Cargo binary path from a fresh clone, run `cargo install --locked --path crates/zams-cli`.

## Linux release binaries

The [release workflow](.github/workflows/release.yml) builds and tests the CLI on native `x86_64` and `aarch64` Linux runners. Archives include license notices; install simulators and PDK models separately.

Download the tarball for your architecture and `SHA256SUMS` from the [v0.4.3 release](https://github.com/ds54e/zams/releases/tag/v0.4.3), then verify and install:

```bash
set -euo pipefail
tag=v0.4.3
asset="zams-$tag-linux-$(uname -m).tar.gz"
awk -v file="$asset" '$2 == file {print $1 "  " file}' SHA256SUMS | sha256sum --check --strict -
tar -xzf "$asset" zams
install -Dm755 zams "$HOME/.local/bin/zams"
"$HOME/.local/bin/zams" --version
```

In GitHub Actions, the [setup-zams action](.github/actions/setup-zams/action.yml) selects the runner architecture, verifies the archive against `SHA256SUMS`, and adds `zams` to `PATH`:

```yaml
steps:
  - uses: ds54e/zams/.github/actions/setup-zams@v0.4.3
    with:
      version: v0.4.3
  - run: zams --version
```

For an independent checksum pin, pass the expected 64-digit hexadecimal digest for that architecture as the `sha256` input.

## Release scope

The [changelog](CHANGELOG.md) records shipped changes through `v0.4.3`. Use the following maturity levels when choosing a workflow:

| Maturity | Workflows | What to expect |
| --- | --- | --- |
| **stable-candidate** | `op`, `dc`, `ac`, `tran`, `noise`, `stb`, `sens`, `sp`, `pz`, `gm-id`, `pdk install\|doctor`, `check-bin`, `wave` (`XWF2`), `rc --reduce`, `mc`/`pvt`/`*match`, Floquet RC, and Icarus SAR co-simulation | Regression-tested on Public CI and the 60-circuit open-PDK corpus with `{1, 20}`-thread `0 ULP` repeatability. |
| **experimental** | Two-tone and autonomous `hb`/`pac`/`pxf`/`pnoise`/`floquet`, envelope analysis, `why`, `ledger`, `multiverse`, `rerun`, `forall`, `prove`, `margin`, `rescue`, `dbeta`, and OSDI 0.5 modules | Check convergence against a simpler reference before relying on a new model or operating range. |
| **experimental** | VPI synchronization at 1 fs, multi-island co-simulation, real-number and EEnet ports, cross-backend restore, and FST export | Pin the simulator version and retain the XWF2 recording and event log for comparison. |

## Analysis and dialect support

| Analysis | Supported inputs and results |
| --- | --- |
| DC and small signal | `.op` computes the operating point, [`.dc Vin LIST 0 1 0.5`](crates/zams-cli/examples/spice-front.md#dc-list-sweeps) sweeps a source in the given order, and `.ac` gives the complex response about the bias point. `.xf` gives gain from each independent source to a selected output. |
| Noise, stability and sensitivity | `.noise` gives output and input-referred spectra. `.stb` measures loop gain and stability margins at a directed probe. `.sens` computes DC and AC adjoint sensitivities. Use `zams pz` with a `.pz` card to extract poles and zeros for lumped circuits. |
| Ports and networks | `.sp` computes scattering parameters and two-port noise and stability metrics. Import Touchstone `.s1p` through `.s16p`. Use `--mixed-mode` for the mixed-mode scattering matrix (`S_mm`) with Sdd, Sdc, Scd and Scc blocks. Touchstone v1 export uses physical ports. |
| Transient | `.tran` integrates the circuit. Use [`.meas`](crates/zams-cli/examples/spice-front.md#find-when-and-deriv-measurements) for `FIND`, `WHEN` and `DERIV`. `zams sim --save-state` and `--restart` save and resume an analog run with an XAMSCKP2 checkpoint. |
| Monte Carlo and corners | Use `zams mc` for seeded DC, transient, AC, stability or co-simulation trials, and `zams pvt` for process-voltage-temperature sweeps. [Spectre `statistics`](crates/zams-cli/examples/spice-front.md#spectre-monte-carlo) supports `process` and `mismatch` variation with `correlate` and `truncate`. |
| Mismatch | `dcmatch` and `acmatch` project statistical variation onto DC and AC outputs. `tranmatch` estimates crossing or delay spread, `stbmatch` estimates stability margin spread and `hbmatch` estimates harmonic spread. |
| Shooting and Floquet | `pss` finds a forced or autonomous periodic orbit. `pac` measures small-signal frequency conversion and `pnoise` computes periodic white noise or oscillator phase noise. `floquet` computes periodic stability multipliers. |
| Harmonic balance | Single-tone `hb` reports the spectrum and THD. Use `--tones` for two-tone mixing and `--envelope` for modulated carriers. Spectre `hbac`, `hbxf` and `hbnoise` select conversion gain, periodic transfer and periodic noise. Use `zams hb --pxf` for unit-source gains. `zams rf --engine hb` measures compression, IIP3 and noise figure (NF). |
| Diagnostics and design exploration | `gm-id` extracts transistor sizing tables; `why`, `ledger`, `multiverse`, `rerun`, `forall`, `prove`, `margin`, `rescue`, and `dbeta` support automated root-cause, corner exploration, and verification workflows. |
| Transmission lines | SPICE O cards accept LTRA models for distributed lines. Multiconductor transmission lines (MTL) support up to four signal conductors and frequency-domain RLGC models with Djordjevic-Sarkar dielectric dispersion. The front end accepts Spectre `mtline` and HSPICE W cards. |
| Behavioral and compact models | SPICE E/G `LAPLACE` and Spectre `svcvs` / `svccs` implement noiseless rational filters. Load compiled Verilog-A compact models through OSDI `0.3`, `0.4`, or fail-closed `0.5`. Manage local PDK bundles with `zams pdk install`, `zams pdk doctor`, and `zams check-bin`. |
| Mixed signal | `cosim` supports event-driven and sampled exchange, explicit analog islands, checkpoint replay, ADC spectra, jitter and power measurements. Use `--tick 1fs --sync vpi` on Unix with a C compiler and a simulator with 1 fs precision. |
| Waveforms and parasitics | `zams wave eye` measures an NRZ eye from an `XWF2` recording. Use `--cdr pll` for recovered timing and `--target-ber` for a fitted eye opening. Add `--fst-out` to `cosim` for GTKWave or Surfer. `zams rc --reduce` applies TICER RC reduction to DSPF or [IEEE 1481 SPEF](crates/zams-cli/examples/spice-front.md#ieee-1481-spef-hierarchical-pins) extractions. |

**Model limits.** Periodic noise uses white sources by default; use `flicker=yes` on `.pnoise` or `.hbnoise` to include flicker noise. Lossy coupled lines need a shared modal basis for transient analysis. A LAPLACE pole at the origin requires feedback that gives a regular DC operating point. See [Simulation limits](docs/limits.md) for OSDI 0.5 fail-closed boundaries and offline XWF2 replay notes.

The front-end guide gives deck syntax, terminal order, and working commands. [SPICE and Spectre guide](crates/zams-cli/examples/spice-front.md) · [Examples index](crates/zams-cli/examples/README.md)

## Measured performance and accuracy

### Sealed open-PDK benchmark snapshot

The SHA-256-sealed [published results](docs/status.md) (`docs/status.md`, `docs/status.json`, `docs/timings.json`, `docs/status.sha256`, generated on `2026-12-13` at `v0.4.0`) compare Zams against both **`ngspice-47` KLU** and **`VACASK 0.3.4`** across 60 unmodified open-PDK circuits (30 IHP SG13G2 PSP103 + 30 SkyWater SKY130 BSIM4 4.8.3 ECL-2.0):

- **Accuracy**: `40/40` foundry DC/transient circuits within `≤ 0.0183 mV` peak voltage error vs `ngspice-47` KLU (`41/41` within `≤ 0.0309 mV` vs `VACASK 0.3.4`, `0` skipped).
- **Determinism**: `60/60` bit-identical (`0 ULP`) across `1` and `20` threads.
- **Throughput (`1T`)**: Every SG13G2 (`> 1.16×`) and SKY130 (`≥ 1.30×`) DC/transient circuit in the sealed snapshot outperformed `ngspice-47` KLU at 1 thread.

The benchmark compares simulations using open PDK models and contains no measured silicon data. [Coverage and accuracy limits](docs/limits.md)

### Reproduce or verify the benchmark

Run `./scripts/zams-bench.sh --verify` to verify the SHA-256 seal on `docs/status.md` offline. To run a fresh measurement, point `ZAMS_OSDI_DIR` at the absolute path of a trusted [two-kit certification bundle](crates/zams-cli/tests/silicon_corpus/README.md) and run:

```sh
./scripts/zams-bench.sh --warmup 1 --repeats 3 --out target/bench --format json
./scripts/zams-bench.sh --out target/bench --verify
```

See [Provenance](docs/provenance.md) for bundle inputs, `NGSPICE`/`VACASK` discovery, and `--tier-b` predictive checks.

## Architecture and verification

| Crate | Role |
| --- | --- |
| `zams-api` | Shared netlist IR, diagnostic types, and solver interfaces |
| `zams-detmath` | Deterministic math kernels (`rust-lang/libm` derived) for bit-exact cross-thread parity |
| `zams-osdi` | OSDI `0.3 / 0.4 / 0.5` compact-model loader and Berkeley BSIM4 ECL-2.0 builder |
| `zams-vams` | Verilog-AMS lexer, parser, lint, and OpenVAF `.va` / connectrules elaboration |
| `zams-solve` | Pure-Rust sparse LU, DC/AC/transient, HB/shooting/Floquet, noise, pole-zero, and TICER engine |
| `zams-cli` | Command-line interface, SPICE/Spectre front ends, XWF2/FST waveforms, and mixed-signal `cosim` |

Run `./scripts/check_docs.sh` for documentation parity checks, or see [Contributing](CONTRIBUTING.md) for focused crate tests and [VPI parity measurements](tests_icarus_vpi/RESULTS.md).
