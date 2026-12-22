# Simulation limits

## Transient `.ic` and `uic` on foundry OSDI MOS circuits

Transients starting from `.ic` or `uic` on foundry OSDI MOS decks with an
ideal voltage supply can fail with `"incompatible charge and algebraic
constraints"`, `"underdetermined jump state"` or `"Newton iteration limit"`
(the `i(vdd)` column named in the diagnostic is not the cause). For ring
oscillators, omit `.ic` and start the ring with a short current pulse
instead (for example `Ik n0 0 PULSE(0 50u 10p 1p 1p 50p 1)`).

## Active documentation errata (v0.15.2)

Until the full reference consolidation lands, note these verified behaviors
where older guides lag the `v0.15.2` CLI:

- **`zams check --manifest`:** requires `"schema_version": 2` (v1 manifests are rejected with exit code `2`). Exit codes are `0` (pass), `1` (`FAIL`), `2` (usage/input error), and **`5`** (`INCONCLUSIVE`).
- **`zams wave query` vs `zoom`:** `wave query FILE.zwf` returns sample rows and rejects empty windows; `wave zoom --wave-in FILE.zwf` returns `samples,min,max` (and permits empty windows).
- **`.control` output cards:** `run`, `write`, `wrdata`, `meas`, and `.save` execute in batch mode (they are not ignored).
- **`zams cosim` defaults:** SystemVerilog selects **Xezim first, then Icarus**. Successful runs may replace existing recognized recordings unless you pass `--no-clobber` (checkpoints remain create-only). Default recording filename is `cosim.xwf2` unless `--wave-out` overrides it.
- **PDK installation:** no prebuilt OSDI archive is published on GitHub Releases yet; use the Linux x86_64 source toolchain in [docs/provenance.md](provenance.md#base-toolchain). `zams pdk install --from-archive|--url` is Python-free; named offline kit staging invokes Python.

## Pre-allocation point limits

The CLI checks sweep sizes before allocating the corresponding grids.

- A sweep may contain up to `1_000_000` points. For a deck sweep, multiply
  the axis lengths within each case and add the counts for the base deck and
  all `.alter` cases. The same limit applies to explicit DC lists, nested DC
  sweeps, frequency sweeps and Monte Carlo runs across corners.
- The `.tran` limit is `100_000_000` points, measured as stop time divided
  by the effective step. Both `.tran 1p 20u` and `.tran 10p 1m` fit.
  The CLI rejects `.tran 1p 200u` before simulation.

## Transient charge tolerance

On `cx` and `ax`, `.options chgtol=<value>` sets a charge tolerance floor
in coulombs. Use a finite, positive value. The floor is off by default.
With `--accuracy fast`, `chgtol` defaults to `1e-14` and `trtol` defaults to
`7`. Explicit deck values take precedence. For example, if the deck sets
only `.options trtol=3`, the flag supplies only `chgtol`. The `mx` preset
ignores this charge relaxation.

Avoid `--accuracy fast` for timing signoff or nodes below 10 fF. Edge times
can shift by tens of picoseconds. Changing `chgtol` prevents reuse of
checkpoints and incremental results made with a different charge tolerance.

## MX solver settings

`ZamsEnv` reads and validates solver overrides once per process. The MX
preset accepts three settings. Invalid values and unknown `ZAMS_MX_*`
names cause an error. Remove retired switches from the environment,
even those set to zero.

| Setting | Default | Accepted values |
| --- | --- | --- |
| `ZAMS_MX_MAX_STEP` | `6` | Positive finite multiplier of the transient step ceiling |
| `ZAMS_MX_RADIUS_UV` | `100` | Finite, nonnegative bypass radius in microvolts |
| `ZAMS_MX_GEAR_LTE` | `spice` | `spice` or `strict` Gear local truncation error policy |

## Batch validation

A `.step param` name must resolve in the deck or appear as a free parameter
in an expression. Each SPEF `*D_NET` and DSPF `*|NET` must have a unique
canonical name, including after SPEF `*NAME_MAP` expansion. Parallel
resistors within one block are allowed. For sweeps, JSON records the
coordinates of each run and CSV places the sweep axes under a single header.

## Qualification scope

The 18 decks in [`tests/pdk_qual/`](../tests/pdk_qual) are an **offline
built-in-device smoke pack**. They provide no foundry qualification.
The [foundry tests](pdk_qualification.md) use `v012_pdk_matrix` for the
450/450 primitive cases and `v012_public_designs` for the 270/270 public
design cases across three PDKs (**720/720**, zero skips in v0.12.0), plus
`silicon_corpus` for circuit comparisons. See [README Benchmarks](../README.md#benchmarks)
for current `v0.15.2` speedups.

<a id="experimental-previews-in-v0110"></a>

## Incremental simulation and checkpoint limits

- In v0.15.0, [incremental AMS](incremental_ams.md) restores the MX step
  limiter and pending damping decision from disk. The restored trajectory
  matches the uninterrupted run at `0 ULP` in the limiter tests. Regenerate
  older checkpoints that lack this history before relying on exact continuation.
- `zams cosim --incremental` reuses one coupled prefix checkpoint. The
  digital peer still replays from zero. Edits to the deck, SV sources, Veryl
  project sources or connection map invalidate the prefix. Use `--verify-cold`
  for an independent comparison.
- [Checkpointed transient sensitivities](sens_checkpointed.md) use a fixed
  time grid and a terminal voltage objective. Run
  `zams sens --netlist ladder.sp --checkpoints 4` to use the deck's
  `.sens V(out)` card or
  `zams sens --netlist ladder.sp --probe 'tran(v(out),checkpoints=4)'`
  to specify the voltage directly. The CLI rejects nonpositive budgets
  and any duplicate budget, including a combination of the two forms.
  Transient sensitivity supports `cx` and `ax` and rejects `mx`. The CLI
  disables adaptive stepping. Both full-tape and checkpointed transient
  sensitivity reject `.ic` DC clamps, SPICE `UIC` and Spectre `skipdc=yes`.
  Checkpointed runs also reject switches and projected startup. Sparse
  transpose LU and adaptive stepping are planned for a future release.

## Interpreting the historical 60-circuit benchmark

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
  `0.3`, `0.4` (`352 / 360 B`), and byte-strided OSDI `0.5` descriptors
  (`360 / 368 / 376 / 400 B`). Modules requesting unsupported behavioral or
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

The [Veryl and Celox runners](cosim.md) execute zero-delay RTL and default to
`ZAMS_COSIM_RUNNER_V2` in v0.13.0+. V2 supports four-state logic (`0/1/X/Z`),
wide packed ports (Celox; the standalone Veryl runner retains a 64-bit per-port
limit), `wreal`/`real` ports and Norton UDN (`norton_net`) contributions; legacy
`--protocol-version 1` restricts ports to 1–64-bit two-state logic and rejects
sampled X/Z. Raw bidirectional wires and VPI synchronization remain Xezim/Icarus
features.

Celox [preprocesses SystemVerilog](cosim.md#preprocess-systemverilog-with-celox)
in source order. Use `-I` for include directories, `-D` for macro definitions
and `-f` for filelists. Use local Veryl sources without external project
dependencies.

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
