# Zams

**0.2.0 · v0.3.0 in preparation · verified on Linux x86_64 with Rust 1.100.0**

Zams is a pure-Rust SPICE solver for analog and mixed-signal circuits. It can run a netlist on its own, load Verilog-A compact models through OSDI, or close a feedback loop with a SystemVerilog controller.

[Examples](crates/zams-cli/examples/README.md) · [Limits](docs/limits.md) · [Provenance](docs/provenance.md) · [v0.3.0 roadmap](docs/roadmap.md) · [Contributing](CONTRIBUTING.md) · [Security](SECURITY.md)

## Quick Start

Once built, the pure-Rust solver takes less than 10 seconds to compute the stability of this 16-tile RC ring. The bundled four-tile cell needs no PDK, compact-model library or external simulator. Run from the workspace root with Rust and a system linker. Cargo fetches the locked Rust dependencies on the first build.

```sh
cargo build --release --locked
./target/release/zams --version  # zams 0.2.0
./target/release/zams floquet --netlist crates/zams-cli/examples/floquet_rc.sp --period 1n --seam x3,x0 --cells 4
```

Expect a CSV header and 16 rows. Each of four spatial sectors has four Floquet multipliers. The negative growth rates show that perturbations decay.

For a PDK-less **3-bit SAR co-simulation**, install Icarus Verilog so `iverilog` and `vvp` are on your path. The bundled controller drives a weighted DAC, samples the analog comparator, and prints **`SAR code 101`**.

```sh
./target/release/zams cosim --netlist crates/zams-cli/tests/cosim/sar.cir \
  --sv crates/zams-cli/tests/cosim/sar.sv --top sar \
  --connect crates/zams-cli/tests/cosim/map.json
```

The run writes `cosim.xwf2` and `cosim.events`. For another run, choose fresh paths with `--wave-out` and `--event-log`. Icarus is the default SV backend. Select Xezim with `--sv-backend xezim`. [Co-simulation guide and pin map](crates/zams-cli/examples/cosim.md)

To install `zams` on your Cargo binary path from a fresh clone, run `cargo install --locked --path crates/zams-cli`.

## Linux release binaries

The [release workflow](.github/workflows/release.yml) builds and tests the CLI on native x86_64 and aarch64 Linux runners. The archives include license notices. Install simulators and PDK models separately.

Once v0.3.0 is published, download the tarball for your architecture and `SHA256SUMS` from the [same release](https://github.com/ds54e/zams/releases). In the download directory, run the following commands with Bash and GNU coreutils.

```bash
set -euo pipefail
tag=v0.3.0
asset="zams-$tag-linux-$(uname -m).tar.gz"
awk -v file="$asset" '$2 == file {print $1 "  " file}' SHA256SUMS | sha256sum --check --strict -
tar -xzf "$asset" zams
install -Dm755 zams "$HOME/.local/bin/zams"
"$HOME/.local/bin/zams" --version
```

In GitHub Actions, the [setup-zams action](.github/actions/setup-zams/action.yml) selects the runner architecture, verifies the archive and adds `zams` to the path for later steps. After publication, pin the release tag explicitly.

```yaml
steps:
  - uses: ds54e/zams/.github/actions/setup-zams@v0.3.0
    with:
      version: v0.3.0
  - run: zams --version
```

For an independent checksum pin, pass the expected 64-digit hexadecimal digest for that architecture as the `sha256` input. The action always checks the release's `SHA256SUMS`.

## Release scope

The [changelog](CHANGELOG.md) groups the draft v0.3.0 highlights and the shipped 0.2.0 changes by capability. Use the following maturity levels when choosing a workflow.

| Maturity | Workflows | What to expect |
| --- | --- | --- |
| **stable-candidate** | DC, AC, transient, noise and small-signal analyses, XWF2 recordings, the Floquet RC example and the Icarus SAR example with default synchronization | These are the starting points for regression runs. Public CI checks both Quick Start results. |
| **experimental** | Two-tone and autonomous harmonic balance, envelope analysis, mismatch projections, solver flicker noise and pole-zero extraction | Check convergence and compare with a reference circuit before relying on a new model or operating range. |
| **experimental** | VPI synchronization at 1 fs, multi-island co-simulation, real-number and EEnet ports, cross-backend restore and FST export | Pin the simulator version and retain the XWF2 recording and event log for comparison. |

## Analysis and dialect support

| Analysis | Supported inputs and results |
| --- | --- |
| DC and small signal | `.op` computes the operating point, [`.dc Vin LIST 0 1 0.5`](crates/zams-cli/examples/spice-front.md#dc-list-sweeps) sweeps a source in the given order, and `.ac` gives the complex response about the bias point. `.xf` gives gain from each independent source to a selected output. |
| Noise, stability and sensitivity | `.noise` gives output and input-referred spectra. `.stb` measures loop gain and stability margins at a directed probe. `.sens` computes DC and AC adjoint sensitivities. Use `zams pz` with a `.pz` card to extract poles and zeros for lumped circuits. |
| Ports and networks | `.sp` computes scattering parameters and two-port noise and stability metrics. Import Touchstone `.s1p` through `.s16p`. Use `--mixed-mode` for the mixed-mode scattering matrix (`S_mm`) with Sdd, Sdc, Scd and Scc blocks. Touchstone v1 export uses physical ports. |
| Transient | `.tran` integrates the circuit. Use [`.meas`](crates/zams-cli/examples/spice-front.md#find-when-and-deriv-measurements) for `FIND`, `WHEN` and `DERIV`. `zams sim --save-state` and `--restart` save and resume an analog run with an XAMSCKP2 checkpoint. |
| Monte Carlo | Use `zams mc` for seeded DC, transient, AC, stability or co-simulation trials. [Spectre `statistics`](crates/zams-cli/examples/spice-front.md#spectre-monte-carlo) supports `process` and `mismatch` variation with `correlate` and `truncate`. |
| Mismatch | `dcmatch` and `acmatch` project statistical variation onto DC and AC outputs. `tranmatch` estimates crossing or delay spread, `stbmatch` estimates stability margin spread and `hbmatch` estimates harmonic spread. |
| Shooting | `pss` finds a forced or autonomous periodic orbit. `pac` measures small-signal frequency conversion and `pnoise` computes periodic white noise or oscillator phase noise. For PXF, use the harmonic-balance readout below. |
| Harmonic balance | Single-tone `hb` reports the spectrum and THD. Use `--tones` for two-tone mixing and `--envelope` for modulated carriers. Spectre `hbac`, `hbxf` and `hbnoise` select conversion gain, periodic transfer and periodic noise. Use `zams hb --pxf` for unit-source gains. `zams rf --engine hb` measures compression, IIP3 and noise figure (NF). |
| Transmission lines | SPICE O cards accept LTRA models for distributed lines. Multiconductor transmission lines (MTL) support up to four signal conductors and frequency-domain RLGC models with Djordjevic-Sarkar dielectric dispersion. The front end accepts Spectre `mtline` and HSPICE W cards. |
| Behavioral and compact models | SPICE E/G `LAPLACE` and Spectre `svcvs` / `svccs` implement noiseless rational filters. Load compiled Verilog-A compact models through OSDI 0.3 or 0.4. |
| Mixed signal | `cosim` supports event-driven and sampled exchange, explicit analog islands, checkpoint replay, ADC spectra, jitter and power measurements. Use `--tick 1fs --sync vpi` on Unix with a C compiler and a simulator with 1 fs precision. |
| Waveforms and parasitics | `zams wave eye` measures an NRZ eye from a `XEZIMWF2` recording. Use `--cdr pll` for recovered timing and `--target-ber` for a fitted eye opening. Add `--fst-out` to `cosim` for GTKWave or Surfer. `zams rc --reduce` applies TICER RC reduction to DSPF or [IEEE 1481 SPEF](crates/zams-cli/examples/spice-front.md#ieee-1481-spef-hierarchical-pins) extractions. Use `*DIVIDER` for hierarchy and `*DELIMITER` for pins. |

**Model limits.** Periodic noise uses white sources by default. Use `flicker=yes` on `.pnoise` or `.hbnoise` to include flicker noise. Lossy coupled lines need a shared modal basis for transient analysis. A LAPLACE pole at the origin requires feedback that gives a regular DC operating point.

The front-end guide gives deck syntax, terminal order, and working commands. The Floquet guide covers periodic forcing, sidebands, and the sampled-noise readout. [SPICE and Spectre guide](crates/zams-cli/examples/spice-front.md) · [Floquet and shooting examples](crates/zams-cli/examples/floquet.md)

## Measured performance and accuracy

### Reproduce the public benchmark

The benchmark compares simulations with open PDK models. It contains no measured silicon data. [Coverage and accuracy limits](docs/limits.md)

Run `./scripts/zams-bench.sh --verify` to check the [published results](docs/status.md).
To measure a new run, point `ZAMS_OSDI_DIR` at the absolute path of a trusted
[two-kit certification bundle](crates/zams-cli/tests/silicon_corpus/README.md).
It must include SG13G2 and SKY130 model cards, PSP103 and either Berkeley
BSIM4 ECL or its offline build inputs. Use Python 3, a C compiler, a populated
Cargo cache and ngspice-47 with KLU and OSDI. The runner uses a temporary
PDK cache. It checks the ngspice version and KLU log on live runs.

```sh
./scripts/zams-bench.sh --warmup 1 --repeats 3 --out target/bench --format json
./scripts/zams-bench.sh --out target/bench --verify
```

Run `./scripts/zams-bench.sh --warmup 1 --repeats 3` to generate a release
seal in `docs/`. Quick runs default to `--warmup 0 --repeats 1`. The runner
discards warm-up timings, checks the case results on every run and writes
the measured pairs in order to `timings.json` as `runs_ns`. Speedup divides
the median reference time by the median Zams time. The Markdown report
includes these host-dependent speedups and the promotion gates.
Its footer hashes all preceding bytes. The `status.sha256` sidecar covers
`status.md`, `status.json` and `timings.json`.

The script builds both release binaries offline. Set `NGSPICE` or `VACASK`
to override executable discovery. The runner looks for VACASK 0.3.4 on
`PATH` and then in `$HOME/.local/bin`. Only a missing executable skips
VACASK comparisons. A wrong version, failed ECL probe, crash, failed
comparison, missing required kit or missed deliberate fault fails the run.
Keep the pinned `osdi.h` and `tarballs/ngspice-47.tar.gz` in the bundle
to rebuild a prebuilt BSIM4 ECL library older than its adapter sources.

The three-way table compares the divider and 40 foundry DC and transient
traces against ngspice-47 KLU and VACASK. VACASK uses the same PSP103 and
BSIM4 ECL bundles as Zams. ngspice uses native BSIM4 for SKY130. The Tier-A
suite checks 60 circuits at 1 and 20 threads. Simulator timings include
startup and output. VACASK deck conversion runs before timing.

The MC scalar is DC voltage, AC magnitude,
rising crossing time, unity-gain frequency or first harmonic magnitude.
The self-check injects voltage, grid, non-finite, truncation, speed and σ faults.

Add `--tier-b` for the [first-party predictive manifest](crates/zams-cli/src/bin/bench/tier-b/manifest.csv).
It tests a synthetic MOS1 inverter and a 6T SRAM write and hold. These
**zero-silicon predictive** checks run separately after publication and write
only under `tier-b/` in the output directory. They never enter Tier-A foundry
counts, hashes or exit status.

### Earlier measurements

The chain and ring use the IHP SG13G2 PSP103 model. Both chain timing ratios use the same single-thread ngspice-47 KLU baseline.

| Circuit | Zams | Reference and result |
| --- | --- | --- |
| 1,000-MOS PSP103 chain, 1T | 37.684 s | **1.20× slower** than ngspice-47 KLU (31.288 s). Medians of three alternating runs. |
| Same chain, 4T | 13.780 s with four OSDI workers | **2.27× faster** than the 31.288 s reference. |
| 11-stage PSP103 ring, 9 PVT corners | Frequency error **≤ 12 ppm** vs ngspice-47 | TT, FF and SS, each at −40, 27 and 125 °C. |
| PSP103 and MOS1 inverters | 1.495 mV and 1.664 mV waveform error with a 10 ps TR-BDF2 step | ngspice-47 reference at 0.5 ps. At a 0.5 ps Zams step the errors were 14.85 µV and 10.86 µV. |
| 61-MOS hierarchical PSP103 10-bit SAR front end | 9.96 µV maximum sample-and-hold error, 1.80 mV maximum DAC error | All four comparator decisions agreed with ngspice-47. Resolve-time errors ranged from 0.07 to 0.32 ps. |

In separate development runs, Valgrind reported zero errors and no definitely or indirectly lost bytes across four OSDI checks. With Icarus Verilog 12.0, the synchronization fixture completed 20,000 handshakes at queue depth 1. The 1,024-sample SAR and 2.4 GHz PLL fixtures produced identical trajectory and event hashes across depths 1, 8 and 64. [VPI parity measurements](tests_icarus_vpi/RESULTS.md)

## Architecture and verification

| Crate | Role |
| --- | --- |
| [zams-api](crates/zams-api/) | Host/solver protocol, physical time, logic and Norton boundary values |
| [zams-solve](crates/zams-solve/) | Sparse LU, device equations, time integration and circuit analyses |
| [zams-osdi](crates/zams-osdi/) | OSDI library loading and compact-model state |
| [zams-vams](crates/zams-vams/) | Verilog-AMS parsing and typed model elaboration |
| [zams-detmath](crates/zams-detmath/) | Deterministic math kernels for compact models |
| [zams-cli](crates/zams-cli/) | Netlist front ends, simulation, waveform queries and co-simulation |

Public CI runs formatting, Clippy, workspace tests and the Icarus VPI reference checks on Rust 1.100.0. It checks the CLI version, benchmark checksums, 16 decaying Floquet modes, the SAR code and three 1 fs clock-recovery measurements. It also compares live and offline FST exports byte for byte. [Public CI workflow](.github/workflows/public-ci.yml)

For local model builds, `./scripts/setup_osdi_toolchain.sh` verifies pinned OpenVAF, ngspice-47 and IHP SG13G2 inputs and builds PSP103 and Berkeley BSIM4. Use `--check-only` to verify an existing toolchain. For `./scripts/check_release.sh`, point `ZAMS_OSDI_DIR` at a complete bundle with archived SG13G2 fixtures and the SG13G2 and SKY130 certification inputs. [Required inputs and reproduction steps](docs/provenance.md)

## Compile, simulate and sweep corners

With the OSDI toolchain installed, save this two-terminal model as `load.vams`. For a logic output driving an electrical load, see [Verilog-AMS `connectrules` and cycle checks](crates/zams-cli/examples/cosim.md#verilog-ams-connectrules-and-cycle-checks).

```verilog
module load(inout electrical a, inout electrical b);
  analog begin
    I(a,b) <+ 1e-3 * V(a,b);
  end
endmodule
```

In `bench.sp`, instantiate the emitted model type `<top>_analog`. The generated `model.va` lists terminals in SPICE connection order.

```spice
Conductance at 0.75 V
Vbias rail 0 0.75
.model dut load_analog
Nload rail 0 dut
.tran 1n 4n
.end
```

```sh
zams sim --vams load.vams --netlist bench.sp --probe 'i(vbias)' --verify-ngspice
osdi=$(zams compile load.vams)
zams sim --osdi "$osdi" --netlist bench.sp --probe 'i(vbias)'
```

The CSV reports the signed voltage-source current in amperes (−0.00075 A here). `compile` writes `model.va`, `model.osdi`, its SHA-256 sidecar and `ams.toml` under `$XDG_CACHE_HOME/zams/osdi` (default `~/.cache/zams/osdi`). Use `--cache-dir` to change the location and `--openvaf-bin` or `ZAMS_OPENVAF_BIN` to select the compiler. Deck `pre_osdi` cards can load additional libraries such as PSP103.

[`zams sim --verify-ngspice`](crates/zams-cli/examples/spice-front.md#transient-verification-with-ngspice) compares each emitted probe sample with ngspice. The default absolute tolerance (`--atol`) is 2 mV for voltage and 1 nA for current. The relative tolerance (`--rtol`) defaults to 0.001 of the absolute ngspice value.

`zams sim` enables TRAL by default for this compiled model. Use `--tral off` for a baseline. The stderr summary reports the final sample time, requested stop time, latent hits and active device evaluations. Add `--json-out stats.json` to save the same fields alongside the CSV waveform, or `--json-out -` to print the summary as JSON on stdout.

For a PVT sweep, supply a netlist for each corner with its process model, voltage and temperature. Each analysis uses the ordinary `sim` or `upset` options and runs in its own process.

```sh
zams pvt sim --jobs 2 --corner tt=tt.sp --corner ss=ss.sp --probe 'v(out)'
```

With the Tier 2 bundle installed, run both live CLI regression tests using `ZAMS_OSDI_DIR="$PWD/third_party/osdi" cargo test --offline -p zams-cli --test workflow -- --ignored`.

## License

Licensed under the **Apache License, Version 2.0** ([`LICENSE`](LICENSE)). See [third-party notices](THIRD_PARTY_NOTICES.md), [file annotations](REUSE.toml) and [license texts](LICENSES/).
