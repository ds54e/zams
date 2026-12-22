# Simulation limits

| Error substring | Cause | Exact fix |
| --- | --- | --- |
| `missing --probe` | `zams sim` with `--wave-out`, `--plot-out`, or `--verify-ngspice` has no selected signals | Pass `--probe 'v(out)'`, add `.save v(out)` / `.print tran v(out)` to the deck, or use `zams deck.sp -o out.zwf` for `.tran` |
| `legacy v1 check manifest` | Old qualification input | Set `"schema_version": 2` and convert tolerances to [unit-specific fields](cli.md#check-manifest-v2) |
| `meas requires min/max or target with abs_tol and/or rel_tol` | Incomplete or mixed bound | Use `{"name":"delay","min":0,"max":1e-9}` for a delay in seconds |
| `empty waveform window` | No sample in the query interval | Widen the bounds to a saved timestamp or use `wave zoom --wave-in FILE.zwf` with probe and bounds for a count |
| `connect map schema_version 2 requires auto_connect, domains or v2 settings` | Plain legacy bindings tagged v2 | Remove the version field for [v1 defaults](cosim.md#pin-map) |
| `unknown or removed solver environment override` | Unrecognized MX variable | Unset the named variable, even if its value is zero |
| `invalid solver environment override` | Unsupported value | Unset the variable to restore the [default](#mx-solver-settings) |
| `.tran exceeds point limit` | Stop divided by step exceeds 100 million | For a 200 µs stop use `.tran 2p 200u` or shorten the interval |
| `checkpointed adjoint does not support --preset mx` | Unsupported sensitivity preset | Rerun `sens` with `--preset cx` |
| `checkpointed adjoint requires memoryless OSDI devices` | Native state cannot replay | Remove the checkpoint budget and check full-tape eligibility on the same grid |
| `incompatible charge and algebraic constraints` | Forced initial conditions conflict with ideal drives | On foundry rings remove `.ic` and `uic` and apply the pulse below |
| `underdetermined jump state` | Startup leaves unconstrained storage | Check DC paths with `zams why --netlist ring.sp --analysis jump` and remove forced startup |
| `Newton iteration limit` | Nonlinear solve failed | Run `zams why --netlist ring.sp --live` and inspect the reported sources |

## Transient `.ic` and `uic` on foundry OSDI MOS circuits

Transients starting from `.ic` or `uic` on foundry OSDI MOS decks with an
ideal voltage supply can fail with `"incompatible charge and algebraic
constraints"`, `"underdetermined jump state"` or `"Newton iteration limit"`
(the `i(vdd)` column named in the diagnostic is not the cause). For ring
oscillators, omit `.ic` and `uic` and start the ring with a short current pulse
instead (for example `Ik n0 0 PULSE(0 50u 10p 1p 1p 50p 1)`).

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

Leave `ZAMS_OSDI_BATCH` unset. The Berkeley BSIM4 adapter batches by default. For [qualification](pdk.md#qualification), distinguish the 18 offline decks from native model comparisons.

<a id="experimental-previews-in-v0110"></a>

## Incremental simulation and checkpoint limits

- [Analog checkpoints](netlists.md#incremental-ams) bind solver settings and startup history. Regenerate older MX checkpoints for exact continuation. Keep charge tolerance fixed.
- [Coupled reuse](cosim.md#reuse-a-coupled-boundary) restores one prefix and replays digital exchanges from zero. Edits to sources or pins invalidate reuse. Use `--verify-cold` to compare with a fresh run.
- [Transient sensitivities](analyses.md#checkpointed-transient-sensitivity) require a smooth fixed grid and a terminal voltage referenced to ground. Use cx or ax. Specify a positive checkpoint budget once. Both full tape and replay reject `.ic` DC clamps, UIC and Spectre `skipdc=yes`. Checkpoint replay also rejects switches, hysteresis, noise, TRAL, projected startup and non-replayable hidden state. The snapshot budget does not bound total process memory.

## Choosing a model or analysis

- The [front end](netlists.md) accepts subsets
  of SPICE and Spectre. Check terminal order, scale, device type and the
  selected library section when importing a deck.
- The Berkeley BSIM4 adapter supports quasi-static operation. It lacks
  non-quasi-static support. The SKY130 test library covers the two 1.8 V MOS
  families used by the corpus.
- The [OSDI loader](../crates/zams-osdi/src/library.rs) supports OSDI
  `0.3`, `0.4` (`352/360 B`), and byte-strided OSDI `0.5` descriptors
  (`360/368/376/400 B`). Modules requesting unsupported behavioral or
  time-discontinuity features (`HIDDEN_STATE`, `INITIAL_STEP`, `FINAL_STEP`,
  `absdelay`, `transition`, or `discontinuity`) fail closed.
  The loader also rejects unknown module flags.
- Periodic noise defaults to white sources. Enable flicker noise with
  `flicker=yes` on `.pnoise` or `.hbnoise`. For a LAPLACE pole at the
  origin, provide feedback that yields a regular DC operating point. Lossy
  coupled lines need a common modal basis for transient analysis.
- For periodic RF, OSDI 0.5, or checkpointed sensitivity workflows, check convergence
  against a simpler reference. Halve the maximum time step or increase the
  harmonic count and compare the quantity you intend to report.
- A 1 fs tick requires matching simulator precision. Keep the event log with
  its XWF2 recording to reproduce a mixed-signal export. `wave query` returns stored rows.
  `wave find` interpolates crossings between them. Narrow spikes between
  saved grid points can be missed. See the
  [co-simulation guide](cosim.md).

## External digital controllers

The [Veryl and Celox runners](cosim.md) execute zero-delay RTL and default to
`ZAMS_COSIM_RUNNER_V2`. V2 supports four-state logic (`0/1/X/Z`),
`wreal`/`real` ports and Norton UDN (`norton_net`) contributions. Celox supports
wide packed ports. Veryl limits each port to 64 bits. Legacy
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
  requires `python` and MSVC `cl.exe` (Visual Studio Build Tools). Building
  `sg13g2` from Verilog-A source requires the pinned `openvaf-r` digest
  (prebuilt `.osdi` bundles remain installable offline).
- When verifying published benchmark seals (`zams-bench --verify`) from a Git
  checkout on Windows, check out with LF line endings
  (`git config --global core.autocrlf false`) so SHA-256 digests match the
  published Unix files byte for byte.
