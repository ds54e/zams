# Zams

[![Public CI](https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main)](https://github.com/ds54e/zams/actions/workflows/public-ci.yml)
[![Release](https://img.shields.io/github/v/release/ds54e/zams?label=release&color=informational)](https://github.com/ds54e/zams/releases)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue)](LICENSE)

**Z** stands for **zero lock-in** — an open-source analog and mixed-signal (AMS) simulator in Rust for SPICE, RF, Verilog-A models via OSDI, open PDKs, and SystemVerilog or Veryl co-simulation, with no license server.

[Try it](#try-it-in-30-seconds) · [Benchmarks](#benchmarks) · [Release scope](#release-scope) · [Examples](crates/zams-cli/examples/README.md) · [Changelog](CHANGELOG.md) · [Discussions](https://github.com/ds54e/zams/discussions)

## Why Zams

- **Unmodified open-PDK foundry models**: Runs IHP SG13G2 (`PSP103`) and SkyWater SKY130 (`BSIM4` low-voltage MOS) model files directly via OSDI `0.3 / 0.4 / 0.5`.
- **Bit-exact parallel determinism**: `1`-thread and `20`-thread runs produce bit-identical (`0 ULP`) outputs with the same binary across the 60-circuit open-PDK corpus.
- **One CLI for analog, RF, variation, and co-sim**: SPICE/Spectre front ends, periodic/RF (`hb`, `pac`, `pnoise`, `pss`, `floquet`), `405×–1,186×` faster adjoint `*match`, `gm-id`, SPEF/DSPF RC reduction, and SPICE-top or SV-top mixed-signal co-simulation (per-instance `spice`/`osdi`/`svrnm`/`rtl`/`veryl` view-swapping, automatic connect-module insertion, user-authored Verilog-AMS `connectmodule`s, raw single-pin `inout wire`, scoped IE cards, and lockstep with Icarus Verilog, Verilator DPI, Xezim, or the [Veryl and Celox runners](docs/cosim.md)).
- **Actionable diagnostics** identify floating nodes and report `file:line` for missing libraries and unsupported `.control` commands. Use `zams why` (experimental) or compare results with `--verify-ngspice`.
- **Open formats, Apache-2.0** — Export `XWF2`, `FST`, `VCD` or SPICE3 `.raw` waveforms. Verify release checksums and SHA-256-sealed benchmarks offline.

## Try it in 30 seconds

Download the Linux (`x86_64`, `aarch64`) or Windows (`x86_64`) binary from [v0.11.0](https://github.com/ds54e/zams/releases/tag/v0.11.0). For CI, use [`setup-zams@v0.11.0`](.github/actions/setup-zams/action.yml). To build from source, run `cargo install --locked --path crates/zams-cli`.

```bash
set -euo pipefail
tag=v0.11.0
asset="zams-$tag-linux-$(uname -m).tar.gz"
curl -fsSLO "https://github.com/ds54e/zams/releases/download/$tag/SHA256SUMS"
curl -fsSLO "https://github.com/ds54e/zams/releases/download/$tag/$asset"
awk -v file="$asset" '$2 == file {print $1 "  " file}' SHA256SUMS | sha256sum --check --strict -
tar -xzf "$asset" zams && install -Dm755 zams "$HOME/.local/bin/zams"
zams --version  # zams 0.11.0
```

On Windows x64, download `zams-v0.11.0-windows-x86_64.zip` and `SHA256SUMS` from the same release (standalone static-CRT `zams.exe`, no separate Visual C++ Redistributable required).

Try the experimental `hb` and `pac` commands on this RF mixer. The conversion-gain check runs without a PDK or external tools.

```bash
cat <<'EOF' > rf_mixer.sp
Ideal RF multiplier driven by a 1 MHz local oscillator
Vlo lo 0 SIN(0 1 1meg)
Vrf rf 0 DC 0 AC 1
Bmix out 0 V=v(rf)*v(lo)
.hb 1meg 2
.end
EOF
zams hb --netlist rf_mixer.sp --probe 'v(out)' --pac 100k
```

Expect the two first-order conversion sidebands at `-900 kHz` and `1.1 MHz`, each at `0.5 V/V` (`-6.02 dB`).

## Benchmarks

### v0.11.0 · SKY130 11-bit SAR ADC PEX (`b01_4conv.sp`)

**Six P-cores finished four conversions in 39.18 s**, the fastest single-rate reduced-Newton run. All speedups use the same `ngspice-47` KLU 1T baseline of **591.49 s**. We ran Zams on one idle EX44 (Intel Core i5-13500, load 0.00) with `bsim4_ecl.osdi` and the default settings of `zams sim --preset mx`.

| Simulator | Threads | Wall time | Speedup vs ngspice-47 KLU 1T |
| --- | --- | ---: | ---: |
| ngspice-47 KLU + OpenMP | 1T | 591.49 s | 1.00× |
| ngspice-47 KLU + OpenMP | 6T | 432.36 s | 1.4× |
| ngspice-47 KLU + OpenMP | 12T | 493 s | 1.2× |
| Zams MX | 1T | 101.79 s | 5.81× |
| Zams MX | 6T (6 P-cores) | **39.18 s** | **15.10×** |
| Zams MX | 12T | 40.53 s | 14.59× |
| Zams MX | 20T | 43.62 s | 13.56× |

All five sampled ADC codes matched ngspice exactly (`0.0 LSB`, `[951, 1093, 1231, 1364, 1487]`). The complete Zams waveforms were bit-identical (`0 ULP`, SHA-256 prefix `0bcebd74c14120fd`) across 1T, 6T, 12T and 20T.

[1T wall time](CHANGELOG.md#0110---2026-12-21) fell from 106.32 s (a same-host v0.10.0 comparison rerun) to 101.79 s. The [published v0.10.0 table](CHANGELOG.md#0100---2026-12-21) reported 113.53 s at 1T and a best time of 44.19 s (13.38×) at 12T. The **20×** target (`≤ 29.57 s`) moves to [v0.15.0 asynchronous multi-rate FastSPICE](docs/roadmap.md#v0150-b01-profiler-decision), conditional on a GO from the real B01 CCC activity profiler.

### Foundry primitive qualification

All **450/450** cases passed against pinned `ngspice-47` with zero skips and `0 ULP` between 1T and 4T. Each kit contributed 150 cases (10 benches × 5 corners × 3 temperatures) at a fixed supply voltage. The [qualification guide](docs/pdk_qualification.md) reports errors for SKY130, GF180MCU and IHP SG13G2 separately and explains how to run the independent 18-deck offline smoke pack.

### Earlier benchmarks

From the SHA-256-sealed `v0.6.0` open-PDK report in [`docs/status.md`](docs/status.md) and the verified `v0.5.2` full-subsystem report in [`docs/subsystems.md`](docs/subsystems.md) (verify offline with `./scripts/zams-bench.sh --verify` and `sha256sum -c docs/subsystems.sha256`; simulation-to-simulation, no measured silicon data):

| Comparison | Result |
| --- | --- |
| **vs `ngspice-47` KLU** | `40/40` foundry DC/transient circuits within `≤ 0.0182 mV`; `1.39×–28.20×` faster at 1 thread on small (`< 0.5 s`) circuits. |
| **vs `VACASK 0.3.4`** | `41/41` circuits within `≤ 0.0309 mV` (`0` skipped); Zams faster on `37/41`, VACASK faster on `4/41` (`0.97×–3.15×`). |
| **Full open-PDK subsystems** | `4/4` passed (`0 ULP` `1T == 20T`) vs `ngspice-47` KLU in the verified `v0.5.2` subsystem seals (`docs/subsystems.md`): SKY130 11-bit SAR ADC (`0 LSB`, `19.88 ps` edge), SG13G2 8-bit Video DAC (256-code DC `0.112 nV` + carry `0.605 mV`), and SG13G2 SSTL-2 64-UI eye (`47.7 nV`, `7.67 fs`). |
| **Parallel determinism** | `60/60` corpus + `4/4` subsystems bit-identical (`0 ULP`) across `1` and `20` threads with the same binary. |
| **Adjoint mismatch** | `5/5` `*match` projections vs `4,096–65,536`-trial Monte Carlo, `405×–1,186×` faster. |

Historical quiet-host timings for the 3,700-transistor SKY130 PEX SAR ADC (`b01_sar`, four conversions, `20` threads, `--tral off`) were `782.29 s` on `v0.5.1`, `622.26 s` on `v0.5.2` and `613.21 s` on `v0.6.0`. These timings are unsealed.

For `v0.6.2`, the 64-point and 256-point coherent SAR FFT comparisons reported a maximum code difference of `0.0 LSB` against ngspice-47 KLU. To try the opt-in large-PEX speedup, run `zams sim` with `--tral off --condense on` and set `ZAMS_OSDI_BATCH=1` for batch-capable OSDI models.

## Release scope

Zams v0.11.0 resolves [16/16 open GitHub issues](CHANGELOG.md#0110---2026-12-21) and adds 13 fixes for HB, PSS and shooting noise. [Incremental checks](docs/incremental_ams.md) and [checkpointed transient sensitivities](docs/sens_checkpointed.md) are **experimental previews**.

Use `zams sim --preset cx` for the default reference path, `ax` for reduced Newton with static folding, or `mx` for additional RC reduction and relaxed time stepping. Both `ax` and `mx` default to `--tral off`. Check the sampled quantities of interest against a reference when applying `mx` to a new circuit.

SPICE and Spectre decks can reference `$PDK_ROOT` directly. To export a SPICE3 waveform, add `--raw-out results.raw` to `zams sim`, `zams dc` or `zams ac`. Add `--raw-ascii` for text output.

Run a Veryl controller with `zams cosim --veryl` or select `--digital-backend celox` for SystemVerilog or Veryl. The [runner guide](docs/cosim.md) covers installation and a three-bit SAR comparison against Icarus.

| Maturity | Workflows |
| --- | --- |
| **stable-candidate** | `op`, `dc`, `ac`, `tran`, `noise`, `stb`, DC/AC `sens`, `sp`, `pz`, `gm-id`, `pdk install\|doctor`, `check-bin`, `wave` (`XWF2`), `rc --reduce`, `mc`/`pvt`/`*match`, Floquet RC, and SPICE-top mixed-signal co-simulation (`--config`, ACMI, `--ie-report`, `-f`, Icarus & Xezim). |
| **experimental** | `check --incremental`, [transient `sens`](docs/sens_checkpointed.md) with `--checkpoints N` or `tran(...,checkpoints=N)`, two-tone and autonomous `hb`/`pac`/`pxf`/`pnoise`/`floquet`, envelope analysis, `why`, `ledger`, `multiverse`, `rerun`, `forall`, `prove`, `margin`, `rescue`, `dbeta`, OSDI `0.5` modules, Veryl and Celox runners, 1 fs VPI sync, multi-island co-sim, and FST export. |

See [Simulation limits](docs/limits.md) for benchmark scope, OSDI `0.5` fail-closed boundaries, and offline `XWF2` replay notes.

## Where next

| Resource | What it covers |
| --- | --- |
| [Examples](crates/zams-cli/examples/README.md) | Runnable analog, RF, transmission-line, SPEF, and 3-bit SAR co-simulation commands |
| [SPICE & Spectre guide](crates/zams-cli/examples/spice-front.md) | Supported netlist syntax, `.meas`, and Spectre Monte Carlo `statistics` |
| [Co-simulation guide](crates/zams-cli/examples/cosim.md) | Pin maps, Verilog-AMS `connectrules`, 1 fs VPI sync, and FST export |
| [Limits & provenance](docs/limits.md) · [Provenance](docs/provenance.md) | Accuracy limits, OSDI `0.5` boundaries, and `ZAMS_OSDI_DIR` bundle layout |
| [Benchmarks](docs/status.md) · [Subsystems](docs/subsystems.md) | SHA-256-sealed 60-circuit open-PDK corpus and full-subsystem reports |
| [Changelog](CHANGELOG.md) · [Roadmap](docs/roadmap.md) | Changes through `v0.11.0` and targets for `v1.0.0` |
| [Discussions](https://github.com/ds54e/zams/discussions) · [Issues](https://github.com/ds54e/zams/issues) · [Contributing](CONTRIBUTING.md) | Design RFCs, bug reports, local checks, and [security reporting](SECURITY.md) |

## License

Licensed under the [Apache License, Version 2.0](LICENSE). See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and `LICENSES/` for third-party notices.
