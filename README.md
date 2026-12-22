# Zams

[![Public CI](https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main)](https://github.com/ds54e/zams/actions/workflows/public-ci.yml)
[![Release](https://img.shields.io/github/v/release/ds54e/zams?label=release&color=informational)](https://github.com/ds54e/zams/releases)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue)](LICENSE)

**Zams** is a fast, deterministic open-source analog and mixed-signal (AMS) simulator written in Rust. Run SPICE or Spectre circuits, load Verilog-A open-PDK models via OSDI, or co-simulate SystemVerilog and Veryl controllers with transistor netlists.

[Install](#install) · [60-second quickstart](#first-results-in-60-seconds) · [Benchmarks](#benchmarks) · [Commands & presets](#cli-reference) · [AI agents & docs](#ai-agents-and-documentation) · [Changelog](CHANGELOG.md)

## Install

Download the archive for Linux (`x86_64` or `aarch64`) or Windows (`x86_64`) and `SHA256SUMS` from [Releases](https://github.com/ds54e/zams/releases), then put `zams` on your `PATH`. Prebuilt Linux binaries target **Ubuntu 24.04+ (`glibc 2.39+`)**; build from source on older distributions. Check `zams --version` for `zams 0.15.2`.

> **Windows:** **WSL2 Ubuntu 24.04** is recommended for Xschem and bundled `zams-xezim`. Native Windows runs `zams.exe` + `zams-celox-cosim.exe` + optional Icarus Verilog.

<details>
<summary>Download and verify the Linux binary (Bash)</summary>

```bash
(
  set -euo pipefail
  tag=v0.15.2
  asset="zams-$tag-linux-$(uname -m).tar.gz"
  url="https://github.com/ds54e/zams/releases/download/$tag"
  curl -fsSLO "$url/SHA256SUMS"
  curl -fsSLO "$url/$asset"
  awk -v file="$asset" '$2 == file {print $1 "  " file}' SHA256SUMS | sha256sum --check --strict -
  tar -xzf "$asset" zams
  install -Dm755 zams "$HOME/.local/bin/zams"
)
export PATH="$HOME/.local/bin:$PATH"
zams --version
```

</details>

For CI, use [`setup-zams`](.github/actions/setup-zams/action.yml) with `version: v0.15.2`. To build from source or run repository examples: `git clone https://github.com/ds54e/zams && cd zams && cargo install --locked --path crates/zams-cli`.

## First results in 60 seconds

Open a POSIX shell in an empty directory with only the `zams` binary installed — no repository clone, PDK, Python, or digital simulator required.

```sh
zams demo
```

Now run and measure a 1 kΩ / 1 nF RC low-pass filter (`τ = 1 µs`, expect **0.63 V** at `1 µs` and a `0.5 V` crossing near **0.70 µs**):

```sh
cat > rc.sp <<'SPICE'
RC low-pass filter
Vin in 0 PULSE(0 1 0 10n 10n 5u 10u)
R1 in out 1k
C1 out 0 1n
.tran 100n 5u
.print tran v(out)
.end
SPICE
zams sim --netlist rc.sp --wave-out out.zwf
zams wave query out.zwf --probe 'v(out)' --start 1u --end 1u
zams wave find out.zwf --probe 'v(out)' --cross 0.5
```

Run directly with `zams rc.sp`, or add `-o out.fst` to inspect waveforms in GTKWave or Surfer.

## Benchmarks

**Zams `v0.15.2` vs `ngspice-47` KLU:**

| Workload | Zams `v0.15.2` | `ngspice-47` KLU | Speedup |
| --- | ---: | ---: | ---: |
| SKY130 11-bit SAR ADC PEX, **equal threads** (`6T`) | `mx` 6T · **41.54 s** | 6T · 432.36 s | **10.41×** |
| Same SAR ADC PEX, single-thread baseline (`1T`) | `mx` 6T · **41.54 s** | 1T · 591.49 s | **14.24×** |
| Same SAR ADC PEX, `--preset ax` (`12T` vs `1T`) | `ax` 12T · **105.68 s** | 1T · 591.49 s | **5.60×** |
| 16-bit multiplier DC operating point (11,228 MOS) | `1T` · **354.94 ms** | 7.028 s | **19.80×** |

- **SAR ADC (`b01_4conv.sp`, external deck):** four conversions on an idle Intel Core i5-13500 with production `bsim4_ecl.osdi`. All five sampled ADC codes match `ngspice-47` at **`0.0 LSB`** (`[951, 1093, 1231, 1364, 1487]`) on both `ax` (`1T: 296.24 s`, `6T: 114.05 s`, `12T: 105.68 s`) and `mx` (`1T: 101.37 s`, `6T: 41.54 s`, `12T: 42.54 s`, `20T: 43.58 s`), with bit-identical (`0 ULP`) waveforms across measured threads. `mx` relaxes time stepping.
- **Multiplier DCOP:** `zams` ran at `1T` (median of 5); `ngspice-47` thread count was not explicitly pinned.
- **Three open PDKs (`v0.12.0`):** **720/720** primitive and public-design cases across SKY130, GF180MCU and IHP SG13G2 agreed with pinned `ngspice-47` with `0` skips and `0 ULP` (`1T` vs `4T`). These measure simulator agreement, not silicon sign-off.
- See [CHANGELOG.md](CHANGELOG.md#0152---2026-12-22) for `v0.15.2` vs `v0.15.1` kernel speedups, and [docs/status.md](docs/status.md) (`v0.6.0`) / [docs/subsystems.md](docs/subsystems.md) (`v0.5.2`) for historical SHA-256-sealed reports.

## Next steps

| Goal | What you need | Guide |
| --- | --- | --- |
| Open-PDK models (SKY130, SG13G2, GF180MCU) | Linux x86_64, `git clone`, source build (no prebuilt OSDI archive published yet) | [Toolchain setup](docs/provenance.md#base-toolchain) · [PDK guide](docs/pdk_qualification.md) |
| Xschem batch & Annotate OP | `git clone` (`transient.spice` needs no PDK) | [Xschem integration](docs/integrations/xschem.md) |
| RF harmonic balance, P1dB & load-pull | `git clone` (no PDK required for examples) | [Circuit examples](crates/zams-cli/examples/README.md) |
| SystemVerilog / Veryl co-simulation | Companion runner archive (`zams-xezim` / `zams-celox-cosim`) or Icarus | [Co-simulation guide](docs/cosim.md) |

<a id="cli-reference"></a>
<a id="release-scope"></a>

## Commands, presets and limits

**17 primary CLI commands** (`zams COMMAND --help` for full flags; additional advanced aliases remain available):

- **Core analyses:** `demo`, `op`, `dc` (incl. `--gm-id`), `sim`, `ac`, `noise`, `stb`, `rf` (HB/P1dB/load-pull)
- **Variation & sensitivity:** `sens`, `mc`, `mismatch` (`dc`/`ac`/`tran`/`stb`/`hb`), `pvt`
- **Co-simulation & tooling:** `cosim`, `check`, `why`, `wave`, `pdk` (`install`/`compile`/`doctor`)

**Presets & accuracy:** Use `--preset cx` (default reference), `--preset ax` (reduced Newton with static folding, TRAL off), or `--preset mx` (adds RC reduction and relaxed stepping — validate key metrics against `cx`). Use `--accuracy fast` (or `.options chgtol=1e-14`) only for exploratory `cx`/`ax` runs, not timing sign-off. Use `--raw-out file.raw` (`--raw-ascii` for text) for SPICE3 RAW output.

> **Known `v0.15.2` limit:** Foundry OSDI MOS ring oscillators started with `.ic` / `uic` on an ideal `Vdd` can fail at startup; omit `.ic` and inject a short current pulse instead. See [docs/limits.md](docs/limits.md#transient-ic-and-uic-on-foundry-osdi-mos-circuits) for the workaround and active errata.

## AI agents and documentation

- **Using an AI coding agent?** Have it run `zams COMMAND --help` and read [docs/limits.md](docs/limits.md) before writing decks or commands.
- **Guides:** [Examples](crates/zams-cli/examples/README.md) · [Co-simulation](docs/cosim.md) · [Xschem](docs/integrations/xschem.md) · [Incremental AMS](docs/incremental_ams.md) · [Limits](docs/limits.md) · [Roadmap](docs/roadmap.md) · [Contributing](CONTRIBUTING.md) · [Security](SECURITY.md)

Licensed under [Apache-2.0](LICENSE) ([THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).
