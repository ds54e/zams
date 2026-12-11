# zams

**0.2.0-rc1 pre-release · Cycle #11 · Linux x86_64 · verified on Rust 1.100.0**

zams is a pure-Rust SPICE solver for analog and mixed-signal circuits. It can run a netlist on its own, load Verilog-A compact models through OSDI, or close a feedback loop with a SystemVerilog controller.

## Quick Start

Once built, the pure-Rust solver takes less than 10 seconds to compute the stability of this 16-tile RC ring. The bundled four-tile cell needs no PDK, compact-model library or external simulator. Run from the repository root with Rust and a system linker. Cargo fetches the locked Rust dependencies on the first build.

```sh
cargo build --release --locked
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

## Analysis and dialect support, Cycles #1–#11

| Analysis | Supported inputs and results |
| --- | --- |
| DC and small signal | `.op` computes the operating point, `.dc` sweeps a source, and `.ac` gives the complex response about the bias point. `.xf` gives gain from each independent source to a selected output. |
| Noise, stability and sensitivity | `.noise` gives output and input-referred spectra. `.stb` measures loop gain and stability margins at a directed probe. `.sens` computes DC and AC adjoint sensitivities. Standalone pole-zero extraction (`.pz`) is unavailable in rc1. |
| Ports and networks | `.sp` computes scattering parameters and two-port noise and stability metrics. Import Touchstone `.s1p` through `.s16p`. Use `--mixed-mode` for the mixed-mode scattering matrix (`S_mm`) with Sdd, Sdc, Scd and Scc blocks. Touchstone v1 export uses physical ports. |
| Transient | `.tran` integrates the circuit. `sim --save-state` and `--restart` save and resume an analog run with an XAMSCKP2 checkpoint. |
| Monte Carlo | Run DC Monte Carlo trials with `zams mc`, a seed and a run count. The CLI supplies the trial settings commonly written on a `.mc` card. Spectre statistics blocks support process and mismatch variation, including `correlate` across parameters or instances. |
| Shooting | `pss` finds a forced or autonomous periodic orbit. `pac` measures small-signal frequency conversion and `pnoise` computes periodic white noise or oscillator phase noise. For PXF, use the harmonic-balance readout below. |
| Harmonic balance | Single-tone `hb` reports the spectrum and THD. Spectre `hbac`, `hbxf` and `hbnoise` select conversion gain, periodic transfer and periodic noise. Use `zams hb --pxf` for unit-source gains. `zams rf --engine hb` measures compression, IIP3 and noise figure (NF). |
| Transmission lines | SPICE O cards accept LTRA models for distributed lines. Multiconductor transmission lines (MTL) support up to four signal conductors and frequency-domain RLGC models with Djordjevic-Sarkar dielectric dispersion. The front end accepts Spectre `mtline` and HSPICE W cards. |
| Behavioral and compact models | SPICE E/G `LAPLACE` and Spectre `svcvs` / `svccs` implement noiseless rational filters. Load compiled Verilog-A compact models through OSDI 0.3 or 0.4. |
| Waveforms and parasitics | `zams wave eye` measures an NRZ eye from a `XEZIMWF2` recording. Use `--cdr pll` for recovered timing and `--target-ber` for a fitted eye opening. `zams rc --reduce` applies TICER RC reduction to DSPF or SPEF extractions. |

**Model limits.** PNoise supports periodically varying white noise. Modulated 1/f PNoise is unsupported. Coupled MTL transient analysis (`.tran`, two to four signal conductors) requires lossless, dispersion-free lines. LAPLACE filters require a strictly stable denominator of degree at most eight and a numerator of equal or lower degree.

The front-end guide gives deck syntax, terminal order, and working commands. The Floquet guide covers periodic forcing, sidebands, and the sampled-noise readout. [SPICE and Spectre guide](crates/zams-cli/examples/spice-front.md) · [Floquet and shooting examples](crates/zams-cli/examples/floquet.md)

## Measured performance and accuracy

The chain and ring use the IHP SG13G2 PSP103 model. Both chain timing ratios use the same single-thread ngspice-47 KLU baseline.

| Circuit | zams | Reference and result |
| --- | --- | --- |
| 1,000-MOS PSP103 chain, 1T | 37.684 s | **1.20× slower** than ngspice-47 KLU (31.288 s). Medians of three alternating runs. |
| Same chain, 4T | 13.780 s with four OSDI workers | **2.27× faster** than the 31.288 s reference. |
| 11-stage PSP103 ring, 9 PVT corners | Frequency error **≤ 12 ppm** vs ngspice-47 | TT, FF and SS, each at −40, 27 and 125 °C. |
| PSP103 and MOS1 inverters | 1.495 mV and 1.664 mV waveform error with a 10 ps TR-BDF2 step | ngspice-47 reference at 0.5 ps. At a 0.5 ps zams step the errors were 14.85 µV and 10.86 µV. |
| 61-MOS hierarchical PSP103 10-bit SAR front end | 9.96 µV maximum sample-and-hold error, 1.80 mV maximum DAC error | All four comparator decisions agreed with ngspice-47. Resolve-time errors ranged from 0.07 to 0.32 ps. |

In separate development runs, Valgrind reported zero errors and no definitely or indirectly lost bytes across four OSDI checks. With Icarus Verilog 12.0, the synchronization fixture reproduced the reference event and trajectory hashes at queue depth 1. The 1,024-sample SAR and 2.4 GHz PLL fixtures matched at depths 1, 8 and 64. [VPI parity measurements](tests_icarus_vpi/RESULTS.md)

## Architecture and verification

| Crate | Role |
| --- | --- |
| [zams-api](crates/zams-api/) | Host/solver protocol, physical time, logic and Norton boundary values |
| [zams-solve](crates/zams-solve/) | Sparse LU, device equations, time integration and circuit analyses |
| [zams-osdi](crates/zams-osdi/) | OSDI library loading and compact-model state |
| [zams-vams](crates/zams-vams/) | Verilog-AMS parsing and typed model elaboration |
| [zams-detmath](crates/zams-detmath/) | Deterministic math kernels for compact models |
| [zams-cli](crates/zams-cli/) | Netlist front ends, simulation, waveform queries and co-simulation |

Public CI checks formatting, Clippy, workspace tests, the release VPI solver bridge, and the RC Quick Start on Rust 1.100.0. A separate stable-toolchain job reports compatibility. [Public CI workflow](.github/workflows/public-ci.yml)

For silicon comparisons, `./scripts/setup_osdi_toolchain.sh` fetches and verifies the pinned OpenVAF, ngspice-47 and IHP SG13G2 inputs. Use `--check-only` to verify an existing bundle, then run `./scripts/check_rc1.sh` for the release-candidate checks. [Toolchain manifest](docs/phase1_toolchain_manifest.md)

## Compile, simulate and sweep corners

With the OSDI toolchain installed, save this two-terminal model as `load.vams`.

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

The CSV reports the signed voltage-source current in amperes (−0.00075 A here). `compile` writes `model.va`, `model.osdi`, its SHA-256 sidecar and `ams.toml` under `$XDG_CACHE_HOME/zams/osdi` (default `~/.cache/zams/osdi`). Use `--cache-dir` to change the location and `--openvaf-bin` or `ZAMS_OPENVAF_BIN` to select the compiler. The CLI uses `/usr/bin/sha256sum` to verify cached binaries. Deck `pre_osdi` cards can load additional libraries such as PSP103.

`sim` enables TRAL by default. Use `--tral off` for a baseline. The stderr summary reports the final sample time, requested stop time, latent hits and active device evaluations. Add `--json-out stats.json` to save the same fields alongside the CSV waveform, or `--json-out -` to print the summary as JSON on stdout.

For a PVT sweep, supply a netlist for each corner with its process model, voltage and temperature. Each analysis uses the ordinary `sim` or `upset` options and runs in its own process.

```sh
zams pvt sim --jobs 2 --corner tt=tt.sp --corner ss=ss.sp --probe 'v(out)'
```

With the Tier 2 bundle installed, run both live CLI regression tests using `ZAMS_OSDI_DIR="$PWD/third_party/osdi" cargo test --offline -p zams-cli --test workflow -- --ignored`.

## License

Licensed under the **Apache License, Version 2.0** ([`LICENSE`](LICENSE)). See [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) for external toolchain and PDK license terms.
