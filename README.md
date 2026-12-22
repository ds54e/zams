# Zams

[![Public CI](https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main)](https://github.com/ds54e/zams/actions/workflows/public-ci.yml)
[![Release](https://img.shields.io/github/v/release/ds54e/zams?label=release&color=informational)](https://github.com/ds54e/zams/releases)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue)](LICENSE)

**Zams** is an open-source analog and mixed-signal simulator written in Rust. Run a SPICE deck, measure a waveform, or connect a SystemVerilog controller to a transistor circuit.

[Install](#install) · [17 commands](#cli-reference) · [Benchmarks](#benchmarks) · [Release scope](#release-scope) · [Examples](crates/zams-cli/examples/README.md) · [Changelog](CHANGELOG.md)

## First results in 60 seconds

[Install Zams v0.15.2](#install) and open a POSIX shell in an empty directory. The first two circuits need only the `zams` binary.

### 1. Check a voltage divider

Run the built-in demo with **zero dependencies**. You can leave PDK setup until step 3.

```sh
zams demo
```

Now check a circuit by hand. Two equal resistors should halve the input voltage.

```sh
cat > divider.sp <<'SPICE'
Equal resistor divider
Vin in 0 2
R1 in out 1k
R2 out 0 1k
.option savecurrents
.dc Vin 0 2 1
.end
SPICE
zams op --netlist divider.sp
zams dc --netlist divider.sp --probe 'v(out)'
```

At the 2 V operating point, `i(vin)` is **−1 mA** because the source supplies current. The DC sweep should give **0, 0.5 and 1 V** at `out` for inputs of 0, 1 and 2 V.

### 2. Measure an RC transient

Replace the lower resistor with a 1 nF capacitor. The 1 kΩ resistor sets a time constant of **1 µs**. At that time, look for about **0.63 V** on the capacitor.

```sh
cat > deck.sp <<'SPICE'
RC low-pass filter
Vin in 0 PULSE(0 1 0 10n 10n 5u 10u)
R1 in out 1k
C1 out 0 1n
.tran 100n 5u
.print tran v(out)
.end
SPICE
zams sim --netlist deck.sp --wave-out out.zwf
zams wave query out.zwf --probe 'v(out)' --start 1u --end 1u
zams wave find out.zwf --probe 'v(out)' --cross 0.5
```

The rising edge crosses 0.5 V at about **0.70 µs**. Keep the `.zwf` recording for more measurements. Run the transient directly with `zams deck.sp`. Add `-o out.fst` to plot the trace in GTKWave or Surfer.

```sh
zams deck.sp -o out.fst
```

### 3. Sweep an open-PDK inverter and use Xschem

Start in the repository root. For this **IHP SG13G2** inverter, set `ZAMS_OSDI_DIR` to the [model bundle](docs/provenance.md#base-toolchain) containing the foundry cards and PSP103 library.

```sh
cat > inv.sp <<SPICE
IHP SG13G2 inverter
.lib "$ZAMS_OSDI_DIR/ihp_sg13g2/models/cornerMOSlv.lib" mos_tt
Vdd dd 0 1.2
Vin in 0 0
Xp out in dd dd sg13_lv_pmos w=1u l=0.13u ng=1
Xn out in 0 0 sg13_lv_nmos w=0.5u l=0.13u ng=1
.dc Vin 0 1.2 0.1
.end
SPICE
zams dc --netlist inv.sp --osdi "$ZAMS_OSDI_DIR/osdi/psp103.osdi" --probe 'v(out)'
```

The output falls from **1.2 V to nearly 0 V** as the input rises. For other kits, see [SKY130 and GF180MCU model coverage](docs/pdk_qualification.md) or try the [OpenRule1um BSIM3v3 inverter](examples/xschem/openrule1um_bsim3v3_inv.spice) with illustrative model cards and `bsim3v3.osdi`.

**Xschem drop-in.** Try the batch launcher with the [RC filter](examples/xschem/transient.spice) even without a PDK. In `IIC-OSIC-TOOLS`, run these commands inside the container and start Xschem from the same shell.

```sh
export PATH="$PWD/integrations/xschem:$PATH"
zams-ngspice -b examples/xschem/transient.spice
```

Open `transient.raw` to see both voltages. To run from the schematic, source [`integrations/xschem/xschem.tcl`](integrations/xschem/xschem.tcl) in `xschemrc`, restart Xschem and select **Simulation and Waves → Zams batch**.

For **Annotate OP**, load a [separate operating-point plot](docs/integrations/xschem.md#annotate-the-operating-point) with saved `@dev[param]` vectors such as `@m1[gm]`.

### 4. Measure RF compression and run mixed-signal co-simulation

**RF.** From the repository root, find the input power where the [amplifier](crates/zams-cli/tests/sp/cubic.sp) loses 1 dB of gain at 1 MHz.

```sh
zams rf --netlist crates/zams-cli/tests/sp/cubic.sp --engine hb \
  --f1 1meg --rs 40 --rl 80 --p1db
```

Expect **3.01 dB** small-signal gain and **−2.19 dBm** at the input compression point.

**Mixed-signal.** On Linux, put the bundled [`zams-xezim`](docs/cosim.md#install-prebuilt-companion-runners) beside `zams`. Copy the [SPICE loads, SystemVerilog driver and pin map](docs/cosim.md#60-second-quickstart) into one directory and run this command there.

```sh
zams cosim load.sp dut.sv --top dut --connect pins.json \
  --probe 'v(p),v(q),v(pad)' --no-wave
```

Look for **1.0 V** at `pad`. The SystemVerilog `norton_net` driver supplies 1.2 V through 200 Ω to a 1 kΩ SPICE load, forming another voltage divider.

Celox and Veryl use `ZAMS_COSIM_RUNNER_V2` by default in v0.13.0. The [backend parity matrix](docs/cosim.md#runner-protocol-and-backend-parity) shows how they exchange four-state logic, real values and Norton contributions with the same SPICE circuit used for Xezim and Icarus VPI.

## Install

Download the CLI archive for Linux (x86_64 or aarch64) or Windows (x86_64) and `SHA256SUMS` from [Releases](https://github.com/ds54e/zams/releases). Prebuilt Linux archives target **Ubuntu 24.04 or newer (`glibc 2.39+`)**; on older Linux distributions, build from source. Verify the archive, extract it and put the executable on your `PATH`. Run `zams --version` to check for `zams 0.15.2`.

> On Windows, **WSL2 Ubuntu 24.04** is recommended for Xschem + bundled `zams-xezim` (matching open-PDK workshops and `IIC-OSIC-TOOLS`).<br>
> Native Windows runs `zams.exe` + `zams-celox-cosim.exe` + user-installed Icarus Verilog (optional).

<details>
<summary>Download and verify the Linux binary with Bash</summary>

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

For CI, use [`setup-zams`](.github/actions/setup-zams/action.yml) with `version: v0.15.2`. To build from a source checkout, run `cargo install --locked --path crates/zams-cli`.

## CLI reference

These 17 commands cover the v0.15.2 workflows (see also the [real-circuit open-PDK corpus](docs/real_corpus.md)). Use `zams COMMAND --help` for options.

| Command | What you can do |
| --- | --- |
| `zams demo` | Try a built-in circuit without a PDK. |
| `zams op` | Inspect device operating points and branch currents. |
| `zams dc` | Solve a bias point, sweep a source, or tabulate `gm/Id` (`--gm-id`). |
| `zams sim` | Run a transient and record voltages or currents. |
| `zams ac` | Compute small-signal gain and phase versus frequency. |
| `zams noise` | Calculate input and output noise spectra. |
| `zams stb` | Measure feedback loop stability. |
| `zams sens` | Find which parameters affect a circuit response. |
| `zams rf` | Measure compression, intercept points and load-pull performance. |
| `zams cosim` | Connect SPICE to SystemVerilog or Veryl. |
| `zams mc` | Sample process and mismatch variation with Monte Carlo trials. |
| `zams mismatch` | Estimate mismatch for `dc`, `ac`, `tran`, `stb` or `hb`. |
| `zams pvt` | Compare results across process, voltage and temperature corners. |
| `zams check` | Compare waveforms and measurements against reference limits. |
| `zams why` | Explain singularities and conflicting drivers. |
| `zams wave` | Measure, compare or export saved `.zwf` waveforms. |
| `zams pdk` | Install, compile, inspect and diagnose device models (`pdk compile`, `pdk doctor`). |

## Benchmarks

### v0.15.2 · B01 SKY130 11-bit SAR ADC PEX (`b01_4conv.sp`)

**14.24× speedup at 6T with `--preset mx` (`41.54 s`)** and **5.60× at 12T with `--preset ax` (`105.68 s`)** for four conversions against the same `ngspice-47` KLU 1T baseline of **591.49 s**. Both presets ran on an idle Intel Core i5-13500 with `bsim4_ecl.osdi` (built via `prepare_bsim4_ecl.py`, `x86-64-v3`) and default preset settings.

| Simulator | Threads | Wall time | Speedup vs ngspice-47 KLU 1T |
| --- | --- | ---: | ---: |
| ngspice-47 KLU + OpenMP | 1T | 591.49 s | 1.00× |
| ngspice-47 KLU + OpenMP | 6T | 432.36 s | 1.37× |
| ngspice-47 KLU + OpenMP | 12T | 493 s | 1.20× |
| Zams AX (`--preset ax`) | 1T | 296.24 s | 2.00× |
| Zams AX (`--preset ax`) | 6T (6 P-cores) | 114.05 s | 5.19× |
| Zams AX (`--preset ax`) | 12T | **105.68 s** | **5.60×** |
| Zams MX (`--preset mx`) | 1T | 101.37 s | 5.84× |
| Zams MX (`--preset mx`) | 6T (6 P-cores) | **41.54 s** | **14.24×** |
| Zams MX (`--preset mx`) | 12T | 42.54 s | 13.90× |
| Zams MX (`--preset mx`) | 20T | 43.58 s | 13.57× |

All five sampled ADC codes matched `ngspice-47` exactly (`0.0 LSB`, `[951, 1093, 1231, 1364, 1487]`) on both `ax` and `mx` (`AX vs MX diff = 0 LSB`). Complete Zams waveforms were bit-identical (`0 ULP`) across 1T, 6T, 12T and 20T on each preset.

Earlier on the same host, [v0.11.0](CHANGELOG.md#0110---2026-12-21) measured `101.79 s` at 1T and `39.18 s` (15.10×) at 6T on `mx`, and [v0.10.0](CHANGELOG.md#0100---2026-12-21) reported `113.53 s` at 1T and `44.19 s` (13.38×) at 12T.

### v0.15.2 · Large-scale DCOP, RC/PEX and RF speedups

Median of 5 end-to-end CLI runs on an idle Ubuntu 24.04 x86_64 workstation (`v0.15.2` vs `v0.15.1` release LTO binaries):

| Benchmark | Zams `v0.15.1` | Zams `v0.15.2` | Speedup vs `v0.15.1` | Reference / accuracy |
| --- | ---: | ---: | ---: | --- |
| 16-bit multiplier DCOP (11,228 MOS, 1T) | 52.156 s | **354.94 ms** | **146.94×** | **19.80×** vs `ngspice-47` (`7.028 s`); `0 ULP` |
| 204,800-node RC+MOS chain DCOP (1T) | 70.073 s | **3.638 s** | **19.26×** | Linear `O(N)` block-local SCC; `0 ULP` |
| TICER `MaxTau` 10,240-node 2D grid (4T) | 10.218 s | **19.29 ms** | **529.68×** | Zero-elimination early exit; byte-identical |
| VBIC 5 GHz periodic stage (1T) | 614.46 ms | **25.77 ms** | **23.84×** | `0.006 mV` vs tight `ngspice-47` |
| IHP SG13G2 PSP103 512-node PEX (`cx` / `fast` / `mx`) | 278.4 ms (`cx`) | **221.7 / 149.4 / 91.9 ms** | **1.26× / 1.83× / 3.03×** | `cx` `0.38 mV`, `fast` `0.12 mV` vs tight `ngspice-47` |
| BSIM4 ECL 1,024-node PEX (`cx` / `--accuracy fast`) | 232.1 ms | **169.9 / 93.8 ms** | **1.37× / 2.48×** | Default `cx` keeps ~1 mV signoff accuracy |

### v0.12.0 · Three open PDKs

**720/720 cases passed against pinned `ngspice-47` references with 0 skips.** The matrix covers 450 primitive cases and 270 public design cases across SKY130, GF180MCU and IHP SG13G2.

| Suite | Cases per PDK | Passed |
| --- | --- | ---: |
| [Device primitives](crates/zams-cli/tests/v012_pdk_matrix.rs) | 10 benches × 15 operating conditions | 450/450 |
| [Public designs](crates/zams-cli/tests/v012_public_designs.rs) | 6 circuits × 15 operating conditions | 270/270 |

Both suites used five process corners and three temperatures per kit. Zams produced bit-identical results at 1T and 4T (`0 ULP`). The [qualification guide](docs/pdk_qualification.md) explains the foundry inputs and the separate 18-deck offline smoke pack. These tests measure simulator agreement, with no silicon measurements or foundry sign-off.

### Earlier benchmarks

<details>
<summary>Open-PDK comparisons, subsystem accuracy and historical timings</summary>

Verify the [v0.6.0 open-PDK report](docs/status.md) with `./scripts/zams-bench.sh --verify` and the [v0.5.2 subsystem report](docs/subsystems.md) with `sha256sum -c docs/subsystems.sha256`. Both checks work offline.

| Comparison | Result |
| --- | --- |
| **vs `ngspice-47` KLU** | `40/40` foundry DC/transient circuits agreed within `0.0182 mV`. Zams was `1.39×–28.20×` faster at 1 thread on small (`< 0.5 s`) circuits. |
| **vs `VACASK 0.3.4`** | `41/41` circuits agreed within `0.0309 mV` (`0` skipped). Zams was faster on `37/41`, VACASK on `4/41` (`0.97×–3.15×`). |
| **Full open-PDK subsystems** | `4/4` passed against `ngspice-47` KLU. Results cover the SKY130 11-bit SAR ADC (`0 LSB`, `19.88 ps` edge), SG13G2 8-bit Video DAC (256-code DC `0.112 nV` + carry `0.605 mV`), and SG13G2 SSTL-2 64-UI eye (`47.7 nV`, `7.67 fs`). |
| **Parallel determinism** | `60/60` corpus + `4/4` subsystems bit-identical (`0 ULP`) across `1` and `20` threads with the same binary. |
| **Adjoint mismatch** | `5/5` `*match` projections vs `4,096–65,536`-trial Monte Carlo, `405×–1,186×` faster. |

Historical quiet-host timings for the 3,700-transistor SKY130 PEX SAR ADC (`b01_sar`, four conversions, `20` threads, `--tral off`) were `782.29 s` on `v0.5.1`, `622.26 s` on `v0.5.2` and `613.21 s` on `v0.6.0`. These timings are unsealed.

For `v0.6.2`, the 64-point and 256-point coherent SAR FFT comparisons reported a maximum code difference of `0.0 LSB` against ngspice-47 KLU. To try the opt-in large-PEX speedup, run `zams sim` with `--tral off --condense on` and set `ZAMS_OSDI_BATCH=1` for batch-capable OSDI models.

</details>

## Release scope

**Circuit simulation.** Use `zams sim --preset cx` for the default reference run. Choose `ax` for reduced Newton with static folding or `mx` for additional RC reduction and relaxed time stepping. The `ax` preset leaves TRAL off. The `mx` preset enables it where supported unless the circuit uses native `bsim4_ecl` devices. Compare the measurements you care about with the reference run before using `mx` on a new design.

**Transient accuracy.** For exploratory runs on `cx` or `ax`, use `--accuracy fast` or set the [charge tolerance](docs/limits.md#transient-charge-tolerance) directly with `.options chgtol=1e-14`. Avoid the fast setting for timing signoff or nodes below 10 fF, where edges can shift by tens of picoseconds.

**Model and waveform exchange.** SPICE and Spectre decks can reference `$PDK_ROOT` in model paths. Use `--raw-out results.raw` with `zams op`, `dc`, `sim`, `ac`, `noise`, `stb`, `sp`, `hb` or `mc` (except cosim) for binary SPICE3 output. Add `--raw-ascii` for text.

**[Incremental simulation](docs/incremental_ams.md).** Use `zams check --incremental` for late stimulus edits or `zams cosim --incremental` to reuse a coupled checkpoint on repeated runs. Add `--verify-cold` to compare with a fresh run.

**Experimental features** include [checkpointed transient sensitivities](docs/sens_checkpointed.md), advanced periodic RF analyses and OSDI 0.5 modules. Check the [simulation limits](docs/limits.md) before relying on these results.

## Where next

| Resource | What it covers |
| --- | --- |
| [Examples](crates/zams-cli/examples/README.md) | Runnable analog, RF, transmission-line, SPEF, and 3-bit SAR co-simulation commands |
| [SPICE & Spectre guide](crates/zams-cli/examples/spice-front.md) | Supported netlist syntax, `.meas`, and Spectre Monte Carlo `statistics` |
| [Xschem setup](docs/integrations/xschem.md) · [Digital runners](docs/cosim.md) | Configure the schematic simulator and choose a co-simulation backend |
| [Co-simulation guide](crates/zams-cli/examples/cosim.md) | Pin maps, Verilog-AMS `connectrules`, 1 fs VPI sync, and FST export |
| [Simulation limits](docs/limits.md) · [Provenance](docs/provenance.md) | Accuracy limits, OSDI `0.5` boundaries, and `ZAMS_OSDI_DIR` bundle layout |
| [Benchmarks](docs/status.md) · [Subsystems](docs/subsystems.md) | SHA-256-sealed 60-circuit open-PDK corpus and full-subsystem reports |
| [Changelog](CHANGELOG.md) · [Roadmap](docs/roadmap.md) | Release history and plans for `v1.0.0` |
| [Discussions](https://github.com/ds54e/zams/discussions) · [Issues](https://github.com/ds54e/zams/issues) · [Contributing](CONTRIBUTING.md) | Design RFCs, bug reports, local checks, and [security reporting](SECURITY.md) |

## License

Licensed under the [Apache License, Version 2.0](LICENSE). See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and [`LICENSES/`](LICENSES/) for third-party notices.
