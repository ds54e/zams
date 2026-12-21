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

Download the prebuilt Linux (`x86_64`, `aarch64`) or Windows (`x86_64`) binary from [v0.10.0](https://github.com/ds54e/zams/releases/tag/v0.10.0) (or use [`setup-zams@v0.10.0`](.github/actions/setup-zams/action.yml) in CI, or `cargo install --locked --path crates/zams-cli`):

```bash
set -euo pipefail
tag=v0.10.0
asset="zams-$tag-linux-$(uname -m).tar.gz"
curl -fsSLO "https://github.com/ds54e/zams/releases/download/$tag/SHA256SUMS"
curl -fsSLO "https://github.com/ds54e/zams/releases/download/$tag/$asset"
awk -v file="$asset" '$2 == file {print $1 "  " file}' SHA256SUMS | sha256sum --check --strict -
tar -xzf "$asset" zams && install -Dm755 zams "$HOME/.local/bin/zams"
zams --version  # zams 0.10.0
```

On Windows x64, download `zams-v0.10.0-windows-x86_64.zip` and `SHA256SUMS` from the same release (standalone static-CRT `zams.exe`, no separate Visual C++ Redistributable required).

Run a self-contained RF mixer conversion-gain check (zero PDK or external tools required; `hb`/`pac` are experimental):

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

### v0.10.0 · SKY130 11-bit SAR ADC PEX (`b01_4conv.sp`)

On EX44 (Intel Core i5-13500), measured against `ngspice-47` KLU 1T (`591.49 s`, `1.00×` baseline):

| Simulator / preset | 1T | 6T | 12T | `{1T, 6T, 12T}` determinism | Accuracy |
| --- | ---: | ---: | ---: | --- | --- |
| `ngspice-47` KLU (`+OpenMP`) | 591.49 s (1.00×) | 432.36 s (1.37×) | 493 s (1.20×) | — | Reference |
| `zams sim --preset ax` | **299.26 s (1.98×)** | **110.76 s (5.34×)** | **105.52 s (5.61×)** | `0 ULP` | `0.0 LSB` |
| `zams sim --preset mx` | **113.53 s (5.21×)** | **45.62 s (12.96×)** | **44.19 s (13.38×)** | `0 ULP` | `0.0 LSB` |

Both `ax` and `mx` match all five sampled ngspice codes (`[951, 1093, 1231, 1364, 1487]`) at `0.0 LSB` with bit-identical (`0 ULP`) waveforms across `1`, `6`, and `12` threads; a separate one-conversion `--preset cx` run matches the golden waveform at `0 ULP`. See the [full v0.10.0 results](CHANGELOG.md#0100---2026-12-21).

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

In `v0.10.0`, `zams cosim --veryl` runs a Veryl controller with `veryl-cosim`. Select `--digital-backend celox` for SystemVerilog or Veryl on Celox. The [runner guide](docs/cosim.md) shows how to install the prebuilt companions or build them from source and check a three-bit SAR conversion against Icarus.

In `v0.7.0`, SPICE and Spectre decks can reference `$PDK_ROOT` directly. To export a SPICE3 waveform, add `--raw-out results.raw` to `zams sim`, `zams dc` or `zams ac`. Add `--raw-ascii` for text output.

In `v0.8.0`, `--preset cx|ax|mx` exposes the Pure-SPICE acceleration stack (`cx` golden `0 ULP` reference, `ax` strict `--tral off` `0.000%` DAE error with static folding, reduced Newton + PassiveSchur cache, Shamanskii residual-only chords and `0.2%` lumped-tangent preconditioning, and `mx` adding TICER RC reduction, TRAL, and protected CMOS dust-cap lumping). On the 11-bit SKY130 PEX SAR ADC (`b01_4conv.sp`, `976.5625 ns`, Intel i5-13500 EX44 vs `ngspice-47 KLU 1T = 591.49 s`, exact `0.0 LSB` codes `[951, 1093, 1231, 1364, 1487]`), `v0.8.0` measures `397.13 s` (`1.49x`) at `1T --preset ax`, `143.66 s` (`4.12x`) / `148.61 s` (`3.98x`) at `12T`/`20T --preset ax`, and `122.97 s` (`4.81x`) at `20T --preset mx`.

| Maturity | Workflows |
| --- | --- |
| **stable-candidate** | `op`, `dc`, `ac`, `tran`, `noise`, `stb`, `sens`, `sp`, `pz`, `gm-id`, `pdk install\|doctor`, `check-bin`, `wave` (`XWF2`), `rc --reduce`, `mc`/`pvt`/`*match`, Floquet RC, and SPICE-top mixed-signal co-simulation (`--config`, ACMI, `--ie-report`, `-f`, Icarus & Xezim). |
| **experimental** | Two-tone and autonomous `hb`/`pac`/`pxf`/`pnoise`/`floquet`, envelope analysis, `why`, `ledger`, `multiverse`, `rerun`, `forall`, `prove`, `margin`, `rescue`, `dbeta`, OSDI `0.5` modules, Veryl and Celox runners, 1 fs VPI sync, multi-island co-sim, and FST export. |

See [Simulation limits](docs/limits.md) for benchmark scope, OSDI `0.5` fail-closed boundaries, and offline `XWF2` replay notes.

## Where next

| Resource | What it covers |
| --- | --- |
| [Examples](crates/zams-cli/examples/README.md) | Runnable analog, RF, transmission-line, SPEF, and 3-bit SAR co-simulation commands |
| [SPICE & Spectre guide](crates/zams-cli/examples/spice-front.md) | Supported netlist syntax, `.meas`, and Spectre Monte Carlo `statistics` |
| [Co-simulation guide](crates/zams-cli/examples/cosim.md) | Pin maps, Verilog-AMS `connectrules`, 1 fs VPI sync, and FST export |
| [Limits & provenance](docs/limits.md) · [Provenance](docs/provenance.md) | Accuracy limits, OSDI `0.5` boundaries, and `ZAMS_OSDI_DIR` bundle layout |
| [Benchmarks](docs/status.md) · [Subsystems](docs/subsystems.md) | SHA-256-sealed 60-circuit open-PDK corpus and full-subsystem reports |
| [Changelog](CHANGELOG.md) · [Roadmap](docs/roadmap.md) | Changes through `v0.10.0` and targets for `v1.0.0` |
| [Discussions](https://github.com/ds54e/zams/discussions) · [Issues](https://github.com/ds54e/zams/issues) · [Contributing](CONTRIBUTING.md) | Design RFCs, bug reports, local checks, and [security reporting](SECURITY.md) |

## License

Licensed under the [Apache License, Version 2.0](LICENSE). See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and `LICENSES/` for third-party notices.
