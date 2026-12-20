# Simulation limits

## Interpreting the benchmark

The [published results](status.md) compare simulators using open PDK models.
They provide no measured silicon data or foundry sign-off. The 60 cases use
30 circuits per kit at the typical corner and 27 °C. SG13G2 uses 1.2 V and
SKY130 uses 1.8 V. A different process corner, temperature, load or time
step needs a new comparison.

| Check | What it establishes |
| --- | --- |
| DC and transient | For 40 circuits the ngspice-47 comparison checks output voltage on the specified grid with a 2 mV absolute limit. Peaks between samples can be missed. |
| AC and noise | Five frequency points check gain and power spectral density. The 2 mV voltage criterion applies only to DC and transient. |
| Thread counts | Agreement at 1 and 20 threads checks repeatability for the tested configurations. Compiler, library and platform changes can affect rounding. |
| Predictive examples | The optional Tier B inverter and SRAM use synthetic models and are excluded from foundry counts. |

The [corpus specification](../crates/zams-cli/tests/silicon_corpus/README.md)
allows up to three solver nonconvergences. Check the actual pass, fail and skip
counts before quoting a result. An unavailable simulator provides no comparison.

## Choosing a model or analysis

- The [front end](../crates/zams-cli/examples/spice-front.md) accepts subsets
  of SPICE and Spectre. Check terminal order, scale, device type and the
  selected library section when importing a deck.
- The Berkeley BSIM4 adapter supports quasi-static operation. It lacks
  non-quasi-static support. The SKY130 test library covers the two 1.8 V MOS
  families used by the corpus.
- **OSDI 0.5 fail-closed compatibility boundary**: `zams-osdi` supports OSDI
  `0.3`, `0.4` (`352 B`), and byte-strided OSDI `0.5` descriptors
  (`360 / 368 / 400 B`). Modules requesting unsupported behavioral or
  time-discontinuity features (`HIDDEN_STATE`, `INITIAL_STEP`, `FINAL_STEP`,
  `absdelay`, `transition`, or `discontinuity`) fail closed with a clear
  diagnostic rather than silently approximating behavior.
- Periodic noise defaults to white sources. Enable flicker noise with
  `flicker=yes` on `.pnoise` or `.hbnoise`. For a LAPLACE pole at the
  origin, provide feedback that yields a regular DC operating point. Lossy
  coupled lines need a common modal basis for transient analysis.
- For [experimental workflows](../README.md#release-scope), check convergence
  against a simpler reference. Halve the maximum time step or increase the
  harmonic count and compare the quantity you intend to report.
- A 1 fs tick requires matching simulator precision. Keep the event log with
  its XWF2 recording to reproduce a mixed-signal export. Offline `XWF2`
  waveform queries use piecewise-linear interpolation between stored samples;
  narrow spikes between saved grid points are not reconstructed. See the
  [co-simulation guide](../crates/zams-cli/examples/cosim.md).

## External digital controllers

The experimental [Veryl and Celox runners](cosim.md) execute zero-delay RTL.
Drive clocks and asynchronous resets through scalar top-level inputs. Use
packed ports of 1–64 bits and initialize outputs before the first sample.
A sampled X or Z stops the run, including a sample taken before a split I/O
update. Use two-state logic or split I/O at the boundary. Raw bidirectional
wires, real ports, EEnet and VPI synchronization are unsupported on this path.

Celox accepts ordered SystemVerilog source paths. Expand includes, macros
and conditional compilation before running it. Use local Veryl sources
without external project dependencies.

## Platform notes (Windows x64)

- Prebuilt native `windows-x86_64` binaries statically link the MSVC C runtime
  and run without a separate Visual C++ Redistributable.
- Co-simulation on Windows supports pipe-mode Icarus Verilog (`--sync sv`).
  VPI shared-library synchronization (`--sync vpi`, `--tick 1fs`) and
  Verilator DPI adapters remain Unix-only.
- Building `bsim4-ecl` from `ngspice-47` source on Windows via `zams pdk install`
  requires `python` and MSVC `cl.exe` (Visual Studio Build Tools); building
  `sg13g2` from Verilog-A source requires the pinned `openvaf-r` digest
  (prebuilt `.osdi` bundles remain installable offline).
- When verifying published benchmark seals (`zams-bench --verify`) from a Git
  checkout on Windows, check out with LF line endings
  (`git config --global core.autocrlf false`) so SHA-256 digests match the
  published Unix files byte for byte.
