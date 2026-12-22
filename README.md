# Zams

[![Public CI](https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main)](https://github.com/ds54e/zams/actions/workflows/public-ci.yml)
[![Release](https://img.shields.io/github/v/release/ds54e/zams?label=release&color=informational)](https://github.com/ds54e/zams/releases)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue)](LICENSE)

**Zams** is a fast, deterministic open-source analog and mixed-signal (AMS) simulator written in Rust. Run SPICE or Spectre circuits, load Verilog-A open-PDK models via OSDI, or co-simulate SystemVerilog and Veryl controllers with transistor netlists.

[Install](#install) · [60-second quickstart](#first-results-in-60-seconds) · [Benchmarks](#benchmarks) · [Commands & presets](#cli-reference) · [AI agents & docs](#ai-agents-and-documentation) · [Changelog](CHANGELOG.md)

## Install

Download the archive for Linux (`x86_64` or `aarch64`) or Windows (`x86_64`) and `SHA256SUMS` from [Releases](https://github.com/ds54e/zams/releases), then put `zams` on your `PATH`. Prebuilt Linux binaries target **Ubuntu 24.04+ (`glibc 2.39+`)**. Build from source on older distributions. Check `zams --version` for `zams 0.15.2`.

> **WSL2 Ubuntu 24.04** is recommended on Windows for Xschem and bundled `zams-xezim`. Native Windows runs `zams.exe` + `zams-celox-cosim.exe` + optional Icarus Verilog.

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

For CI, use [`setup-zams`](.github/actions/setup-zams/action.yml) with `version: v0.15.2`. To build from source or run repository examples, use `git clone https://github.com/ds54e/zams && cd zams && cargo install --locked --path crates/zams-cli`.

## First results in 60 seconds

Open a POSIX shell in an empty directory with only the `zams` binary installed — no repository clone, PDK, Python, or digital simulator required.

```sh
zams demo
```

Now run and measure a 1 kΩ / 1 nF RC low-pass filter (`τ = 1 µs`, expect **0.63 V** at `1 µs` and a `0.5 V` crossing near **0.70 µs**).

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

**Zams `v0.15.2` ran the SAR ADC 10.41× faster than `ngspice-47` KLU at six threads each.**

| Workload | Zams `v0.15.2` | `ngspice-47` KLU | Speedup |
| --- | ---: | ---: | ---: |
| SKY130 11-bit SAR ADC PEX, **equal threads** (`6T`) | `mx` 6T · **41.54 s** | 6T · 432.36 s | **10.41×** |
| Same SAR ADC PEX, single-thread baseline (`1T`) | `mx` 6T · **41.54 s** | 1T · 591.49 s | **14.24×** |
| Same SAR ADC PEX, `--preset ax` (`12T` vs `1T`) | `ax` 12T · **105.68 s** | 1T · 591.49 s | **5.60×** |
| 16-bit multiplier DC operating point (11,228 MOS) | `1T` · **354.94 ms** | 7.028 s | **19.80×** |

- The external SAR ADC deck `b01_4conv.sp` ran four conversions on an idle Intel Core i5-13500 with production `bsim4_ecl.osdi`. All five sampled ADC codes match `ngspice-47` at **`0.0 LSB`** (`[951, 1093, 1231, 1364, 1487]`) on both `ax` and `mx`. Within each preset the waveforms are bit-identical (`0 ULP`) across measured thread counts. `mx` relaxes time stepping.
- The multiplier result uses the median of five single-threaded Zams runs. The ngspice-47 thread count was unpinned.
- For `v0.12.0`, **720/720** primitive and public-design cases across SKY130, GF180MCU and IHP SG13G2 agreed with pinned `ngspice-47` with `0` skips and `0 ULP` (`1T` vs `4T`). This measures simulator agreement and provides no silicon sign-off.
- See [all measurements, run counts and reproduction steps](docs/benchmarks.md) and [raw timings](docs/benchmarks.json).

## Next steps

| Goal | What you need | Guide |
| --- | --- | --- |
| Open-PDK models (SKY130, SG13G2, GF180MCU) | Linux x86_64, `git clone`, source build (no prebuilt OSDI archive published yet) | [PDK setup and qualification](docs/pdk.md) |
| Xschem batch & Annotate OP | `git clone` (`transient.spice` needs no PDK) | [Xschem integration](docs/integrations.md) |
| RF harmonic balance, P1dB & load-pull | `git clone` (no PDK required for examples) | [RF analyses](docs/analyses.md#rf) |
| SystemVerilog / Veryl co-simulation | Companion runner archive (`zams-xezim` / `zams-celox-cosim`) or Icarus | [Co-simulation guide](docs/cosim.md) |

<a id="cli-reference"></a>
<a id="release-scope"></a>

## Commands, presets and limits

[**17 primary CLI commands**](docs/cli.md) cover these tasks. Use `zams COMMAND --help` for flags.

- **Core analyses** · `demo`, `op`, `dc` (incl. `--gm-id`), `sim`, `ac`, `noise`, `stb`, `rf` (HB/P1dB/load-pull)
- **Variation & sensitivity** · `sens`, `mc`, `mismatch` (`dc`/`ac`/`tran`/`stb`/`hb`), `pvt`
- **Co-simulation & tooling** · `cosim`, `check`, `why`, `wave`, `pdk` (`install`/`compile`/`doctor`)

Use `--preset cx` (default reference), `--preset ax` (reduced Newton with static folding, TRAL off), or `--preset mx` (adds RC reduction and relaxed stepping — validate key metrics against `cx`). Use `--accuracy fast` (or `.options chgtol=1e-14`) only for exploratory `cx`/`ax` runs. Use `--raw-out file.raw` (`--raw-ascii` for text) for SPICE3 RAW output.

> **Known `v0.15.2` limit** · Foundry OSDI MOS ring oscillators started with `.ic` / `uic` on an ideal `Vdd` can fail at startup. Omit `.ic` and `uic` and inject a short current pulse instead. See [docs/limits.md](docs/limits.md#transient-ic-and-uic-on-foundry-osdi-mos-circuits) for the startup recipe.

## AI agents and documentation

Start with [llms.txt](llms.txt), the [reference pages](docs/) and [verbatim CLI help](docs/cli-help.txt). Copy this instruction into your agent.

> Read https://raw.githubusercontent.com/ds54e/zams/main/llms.txt (or local llms.txt) and the linked task guide, then verify every flag with `zams COMMAND --help` before running Zams.

[Netlists](docs/netlists.md) · [Analyses](docs/analyses.md) · [Examples](crates/zams-cli/examples/README.md) · [Roadmap](docs/roadmap.md) · [Contributing](CONTRIBUTING.md) · [Security](SECURITY.md)

Licensed under [Apache-2.0](LICENSE) ([THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).
