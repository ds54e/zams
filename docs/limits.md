# Simulation limits

| Error substring | Cause | Exact fix |
| --- | --- | --- |
| `missing --probe` | `zams sim` with `--wave-out` or `--verify-ngspice` has no selected signals | Pass `--probe 'v(out)'`, add `.save v(out)` / `.print tran v(out)` to the deck, or use `zams deck.sp -o out.zwf` for `.tran` |
| `legacy v1 check manifest` | Old qualification input | Set `"schema_version": 2` and convert tolerances to [unit-specific fields](checks.md#check-manifest-v2) |
| `meas requires min/max or target with abs_tol and/or rel_tol` | Incomplete or mixed bound | Use `{"name":"delay","min":0,"max":1e-9}` for a delay in seconds |
| `empty waveform window` | No sample in the query interval | Widen the bounds to a saved timestamp or use `wave zoom --wave-in FILE.zwf` with probe and bounds for a count |
| `MAP-SCHEMA-V3` | Old or misplaced connection fields | Follow the JSON Pointer diagnostics and use the [v3 map sections](cosim.md#pin-map) |
| `unsupported environment variable` | Unlisted Zams variable | Unset the named variable, even if its value is zero |
| `16,000,000 decoded complex entries` | Touchstone file too big | Reduce points |
| `.tran exceeds point limit` | Stop divided by step exceeds 100 million | For a 200 µs stop use `.tran 2p 200u` or shorten the interval |
| `checkpointed adjoint does not support --preset mx` | Unsupported sensitivity preset | Rerun `sens` with `--preset cx` |
| `checkpointed adjoint requires memoryless OSDI devices` | Native state cannot replay | Remove the checkpoint budget and check full-tape eligibility on the same grid |
| `incompatible charge and algebraic constraints` | Forced initial conditions conflict with ideal drives | Check for conflicting voltages. If a ring still fails, try the [pulse below](#transient-ic-and-uic-on-foundry-osdi-mos-circuits) |
| `underdetermined jump state` | Startup leaves unconstrained storage | Check DC paths with `zams why --netlist ring.sp --analysis jump` and remove forced startup |
| `comparator chatter` | A discontinuous behavioral source alternates between two levels during Newton iteration even after step cutbacks | Check the named source at the reported time. Model hysteresis or a continuous transition such as `tanh` |
| `Newton iteration limit` | Nonlinear solve failed | Run `zams why --netlist ring.sp --live` and inspect the reported sources |

## Sampled power domains

`zams study power-fsm` accepts regular files up to 64 MiB, 256-byte names,
4,096 domains, 250,000 samples, 2,000,000 voltages and 65,536 ports total.
Use `-- -weird.json` for a leading dash. Projected actions must fit
8,000,000 even for quiet rails. Multiply samples by the sum of three per
domain, two per isolation port and one per POR port. Only `--out` builds
a timeline, limited to 500,000 entries and 64 MiB. Exceeding a limit exits 3.

## Compiled Verilog-AMS

`sim --vams` and `pdk compile` expand analog and generate loops at compile
time. A `.model` assignment to a parameter that determines the start, limit
or step, even through another default, fails with `VAMS_STRUCTURAL_PARAMETER`
(exit 3). Change the source default and recompile. Rebuild older libraries
to include this check when loading them with `--osdi`.

## Typed Verilog-AMS

`--typed-vams` needs discrete `transition` inputs, constant `idt` ICs
and bare `@(initial_step)`. OP/DC/AC freeze timers and crossings and
reject `above` and startup voltage reads. `UNSUPPORTED_VAMS` exits 3.

## Transient `.ic` and `uic` on foundry OSDI MOS circuits

Nonzero node ICs trigger private-node bias before charge initialization.
Zams recovers mixed-unit constraints when releasing DC `.ic` clamps
and refines failed jumps for floating or weakly grounded charge groups.
The [startup tests](../crates/zams-solve/tests/suite_l5_version/v0160_ic_osdi_jump.rs) cover
loaded and capless rings, coupled nodes and latches. If a jump needs local
charge recovery, the adjoint solver reports an unsupported jump.

For a ring that still fails to start, remove `.ic` and `uic` and inject a
short current pulse such as `Ik n0 0 PULSE(0 50u 10p 1p 1p 50p 1)`.

## Pre-allocation point limits

The CLI checks sweep sizes before allocating the corresponding grids.

- A sweep may contain up to `1_000_000` points. For a deck sweep, multiply
  the axis lengths within each case and add the counts for the base deck and
  all `.alter` cases. The same limit applies to explicit DC lists, nested DC
  sweeps, frequency sweeps and Monte Carlo runs across corners.
- The `.tran` limit is `100_000_000` points, measured as stop time divided
  by the effective step. Both `.tran 1p 20u` and `.tran 10p 1m` fit.
  The CLI rejects `.tran 1p 200u` before simulation. A `.control` program
  also has limits on the plots it keeps and the files it stages.

## Control plots and samples

The same limits apply to `tran` and to `run` with a `.tran` card. A
straight-line script that only runs transients and takes measurements
such as `meas tran peak max v(out)` can accumulate those readings during
the solve without keeping the print grid.

- A program can create 4,096 analysis plots and retain 8,000,000 samples.
  When commands need vectors, count each transient grid as points ×
  (saved signals + 1 for time), including both endpoints. For example,
  `tran 1n 1m` with three signals takes 4,000,004 samples. Parameters,
  measurement data and `let` vectors also use sample space. A `fourier`
  frequency supplied by variable substitution requires six samples per
  retained solver step for each distinct probe. Use `.save`
  to narrow the selection. `destroy` releases the plot's vectors. The
  report keeps the run, so the plot count stays cumulative.
- Staged outputs survive `destroy`. The default `-b` RAW file has its own
  budget. Binary transient output for voltage and current signals can
  hold 128 MiB of sample data at 8 bytes per value, including time.
  Other staged plots, explicit `write` copies and full transient JSON
  tables share a limit of 8,000,000 samples. Up to 4,096 output plots
  can be staged.

Limit errors identify the resource, requested amount and limit. For a
long measurement-only run, use `zams deck.sp` without `-b` to avoid the
default RAW file.

## Interrupted recordings

Use distinct regular files for outputs and checkpoints; avoid symlinks and FIFOs.

On Unix, Ctrl-C or SIGTERM can end a run before its normal cleanup runs.
If a recording was in progress, look for a directory named
`zams-<pid>-<timestamp>-<counter>` beside the requested `sim` output or
in the system temporary directory (`TMPDIR`) for `check` and `mc`. Once
the process has stopped, remove only the directory belonging to that run.

## Large real LU solves

At 100,000 unknowns, `linear::Backend::Auto` begins looking for independent
blocks and shared rails. It uses the declared pattern, including zero slots.
The worker count changes which blocks run together. Schur updates always
follow block order. Smaller systems keep their previous ordering.

Automatic partitioning allows up to 32 stored entries per unknown on average,
1,024 border unknowns, 256 MiB of response values and 2,097,152 potential
interface entries across blocks. A failed interior pivot or an oversized
partition routes the solve to the ordinary direct path. Large sparse direct
factors cap fill at 64 entries per unknown through 250,000 unknowns and
96 above that. Exceeding the cap returns a storage budget error.

For repeated right hand sides, `linear::LinearLu::factor` binds a factor to
an immutable matrix. Its `solve` and `solve_transpose` methods accept vectors
in the original order. `PassiveSchur::solve_transpose` takes the integration
coefficient and the full boundary-first right hand side.

## TICER verification

Through 512 signal ports, `zams pdk rc --reduce` compares all entries of the
port admittance matrix at 0.001, 0.01, 0.1 and 1 times `--fmax`. Ground
does not count as a signal port.

Above 512 ports, `verification=sampled16` means that 16 fixed voltage
probes estimate the **accumulated** error at those four frequencies.
For positive `--rtol`, each approximate pivot also has to pass an exact
complex star (Schur complement) check at `--fmax`. It checks mutual
entries against both endpoint diagonals and checks each total diagonal
change. The per-frequency lines report global estimates.
`max_relative_error` includes the larger of the worst probe estimate
and the worst accepted pivot error. The probes can miss combinations
of errors, so this check cannot certify every entry of the final matrix.

## Transient startup and thermal limits

With `.tran ... uic` or `--uic`, Zams holds the declared terminal voltages
and solves the static equations for each OSDI device's private nodes before
computing charge. Explicit internal conditions such as `.ic v(n1.inner)=0.25`
take precedence. Thermal nodes start at ambient unless explicitly initialized.
Islands with no static path to a held node keep their initial values.

When at least one node has a nonzero initial voltage, OSDI startup also
uses the time-zero waveform values of independent voltage sources to
initialize undeclared terminals connected to ground through one or more
such sources. A floating source chain fixes only voltage differences.
Specify its terminal voltages in `.ic` to set the local bias. With no node
`.ic` or all-zero node conditions, startup skips terminal biasing, including
when a capacitor has an `ic=` override. OpenVAF implicit states still receive
the OSDI initial-condition evaluation. In particular, `idt(x, ic)` starts at
`ic` unless an explicit `.ic` overrides that internal state.

This intentionally changes early samples relative to ngspice-47 `uic`.
For OSDI comparisons, specify every external node in `.ic` and omit `uic`
in ngspice so DC establishes the internal bias. On the unloaded IHP ring,
ngspice-47 `uic` reads 0.786 V at 5 fs on a node initialized to 1.2 V.
The DC-clamped run reads 1.2 V. Waveforms can differ by up to 706 mV.

If a device's local solve fails, including a model abort at a trial voltage,
Zams keeps its declared state and warns. If charge sampling or the first
charge projection fails after biasing, Zams retries once from the original
state and names the affected instances. Four-terminal VBIC can require this
fallback. Errors on the retry propagate. A restart retains the saved state.

Both full-tape and checkpointed transient adjoints reject `uic` startup
at time zero. The initial charge projection can depend on the parameters
being differentiated. Plain transient `sens` rejects `uic`. With `--design`,
Zams applies the specified initial conditions and uses paired forward solves
for derivatives.

- **Backward Euler with switches.** Some voltage-controlled switch decks
  still fail to converge with `--method be`, with TRAL enabled or disabled.
  Try another integration method and check the switching waveform.
  For a behavioral resistor or current source gated by a solved voltage,
  the adaptive solver can bracket a change of state between samples and
  take a short backward Euler step across it, including with TR-BDF2.
  A continuous knee keeps the ordinary error check. A narrow condition
  such as `abs(v(t)-0.5)<0.001` can turn on and off within one step.
  If both endpoints agree, the solver can miss both crossings. Limit
  the maximum step to less than the time spent inside the window.
- **Built-in devices with `uic`.** Internal bias initialization applies only
  to OSDI devices. For a built-in diode with `rs=100` and `.ic v(c)=1.0`,
  the voltage at 1 ps can be 1.25 V with `uic` versus 1.04 V with clamped
  DC. Omit `uic` when the internal bias must follow the specified voltages.
- **First step with `uic`.** If Newton fails after repeated step cuts, the
  adaptive solver can retry the largest previously converged backward Euler
  step once without the local truncation error (LTE) check. An LTE rejection
  alone never triggers recovery. This recovers the discharge and ring
  oscillator tests while preserving LTE accuracy on passive RC and LC
  circuits. An inverter can accept a tiny first step inside the
  access-resistance boundary layer and fail on a later step, when this
  recovery is no longer available.

**Thermal accuracy.** The solver scales energy errors by heat capacity
from the thermal Jacobian. BSIM-CMG and BSIM-BULK transients can still
require extra steps.

**VBIC area and noise.** On a level-9 `Q` card, positional area or `area=`
multiplies the number of copies set by `m=`. Zams passes the product as
the OSDI multiplier so VBIC 1.3 counts each emitter once in shot noise.
This models parallel unit emitters for flicker noise as well.

**VBIC self-heating.** A four-pin VBIC `Q` card without an explicit
self-heating setting defaults to `sw_et=0`. Zams warns when the model
specifies `rth > 0` and this default applies. Set `sw_et=1` or `selft=1`
to request self-heating. An `N` card passes the raw OSDI settings through
and preserves the model's own default.

## Transient charge tolerance

On every preset, `.options chgtol=<value>` sets the charge tolerance floor
in coulombs. Use a finite, positive value. The floor is off by default.
An explicit `--chgtol` takes precedence. Changing the charge tolerance
invalidates existing checkpoints and incremental results.

## MX solver settings

Use [the CLI presets](cli.md#presets-and-accuracy) to select solver behavior.
At startup, Zams rejects every unlisted `ZAMS_*` variable with exit 2.
Remove obsolete solver overrides even when their value is zero. Supported
locators include `ZAMS_CACHE_DIR`, `ZAMS_DIGITAL_BIN`, `ZAMS_OPENVAF_BIN`,
`ZAMS_OSDI_DIR` and `ZAMS_SKY130_MODELS`.

## Batch validation

A `.step param` name must resolve in the deck or appear as a free parameter
in an expression. Each SPEF `*D_NET` and DSPF `*|NET` must have a unique
canonical name, including after SPEF `*NAME_MAP` expansion. Parallel
resistors within one block are allowed. For sweeps, JSON records the
coordinates of each run and CSV places the sweep axes under a single header.

The Berkeley BSIM4 adapter batches by default. For [qualification](pdk.md#qualification), distinguish the 18 offline decks from native model comparisons.

## Incremental simulation and checkpoint limits

- [Analog checkpoints](netlists.md#incremental-ams) bind solver settings and startup history. Regenerate older MX checkpoints for exact continuation. Keep charge tolerance fixed.
- [Coupled reuse](cosim.md#reuse-a-coupled-boundary) restores one prefix and replays digital exchanges from zero. Edits to sources or pins invalidate reuse. Use `--verify-cold` to compare with a fresh run.
- CLI [transient sensitivities](sensitivity.md#checkpointed-transient-sensitivity) require a terminal voltage referenced to ground. Derivatives hold the accepted time grid fixed. Use cx or ax. Specify a positive checkpoint budget once. Both full tape and replay reject `.ic` DC clamps, UIC and Spectre `skipdc=yes`. Checkpoint replay also rejects switches, hysteresis, noise, TRAL, projected startup and non-replayable hidden state. The snapshot budget does not bound total process memory.
- [Eye measurements](analyses.md#eye-measurements-and-clock-recovery) with `eye` process up to 2,000,000 accepted TR-BDF2 steps per word. `eye --sens` stores the trajectory for the adjoint and limits it to the smaller of 65,536 steps and 524,288 divided by the number of solver unknowns. Omit `--sens` if you only need the four measurements.

## Automatic feedback search

[`stb --loops`](analyses.md#linear-analyses) shares one probe among controls
on the same node, including a gate and a buffer input. MOS gates linked by
passive components can share a probe even with separate drains. Capacitors
between driven outputs may provide Miller compensation. They stay in the
measured circuit but do not group the inputs.

The probe splits a shared gate or a common feed to individual gate impedances,
including parallel bypass capacitors. With `--parasitics`, the search follows
DSPF and SPEF resistors, coupling capacitors and ideal ties. Probes must split
deck terminals. A passive bypass around the probe, a feed requiring a split
inside an extracted branch or multiport, or no common break puts the group
under `not_analyzed`.

Passive meshes alone yield no probes. The search flags behavioral sources,
current controls and passive feedback from drain to source or collector to
emitter as unsupported. Hidden controls can still leave loops undiscovered.

Each typed Verilog-AMS file participates in the bias and loop solves.
Automatic probing cannot inspect its controls, so even a module with no
remote control appears under `not_analyzed` and makes the result
`INCONCLUSIVE` (exit 5). With `--top`, the entry includes both the module
name and the file path.

## Choosing a model or analysis

- The [front end](netlists.md) accepts subsets
  of SPICE and Spectre. Check terminal order, scale, device type and the
  selected library section when importing a deck.
- The Berkeley BSIM4 adapter supports quasi-static operation. It lacks
  non-quasi-static support. The SKY130 test library covers the two 1.8 V MOS
  families used by the corpus.
- **[OSDI compatibility](../crates/zams-osdi/src/library.rs)** includes 0.3, 0.4 (352 / 360 B) and byte-strided 0.5
  descriptors (360 / 368 / 376 / 400 B). Hidden state requires a 0.5
  accept callback. Transient initialization delivers the requested
  `initial_step` once at the solved time-zero bias with `ANALYSIS_IC`.
  Both `zams sim` and `zams cosim` deliver `final_step` at the transient stop.
  Rust callers use `Simulator::finish_transient()` after the last communication
  interval or `AnalogSolverBridge::finish_transient()` after sealing the stop.
  The 400-byte descriptor can post piecewise-linear transitions and signal
  discontinuities. The optional `RET_FLAG_STOP_STEP` hint (bit 4) marks an
  integration corner for event models. The standard `$stop` terminates the run.
  Transient `absdelay` uses linear interpolation of accepted samples and
  schedules their delayed arrivals. Time-dependent inputs still need a
  suitable step bound or an explicit source edge to resolve changes.
  DC uses the steady-state value. AC and noise sweeps use the exact
  `exp(-jωτ)` phase for each delay evaluated at the operating point.
  XF, PZ, STB, SP, sensitivities, harmonic balance and PSS reject OSDI
  models that declare `absdelay`.
  Some compilers omit lifecycle flags. Zams records source scan results in
  a digest-bound `.osdi.lifecycle` sidecar for compiled VA. The scan cannot
  resolve arbitrary macros or includes. `pdk inspect` reports `lifecycle unknown`
  for inconclusive scans and prebuilt libraries without provenance. These
  libraries can load and may execute unreported hooks during qualification
  or Newton trials. Use only trusted models with independently verified behavior.
- HB requires time-independent OSDI device laws. For models without a
  time-independence guarantee, Zams compares currents, charges, their
  derivatives and step bounds at fixed biases on two grids spanning
  successive periods. A change stops HB and its PAC and PNoise analyses.
  Sampling can miss later or narrower changes. Use `pss`, `pss --pac` or
  `pss --pnoise` for models driven by `$abstime`.
- For OSDI stamps that may depend on time, `sim --fixed-clock` disables
  cycle skipping. Forced PSS compares each model at matching phases of
  successive periods, both at the starting bias and with excited terminals.
  This sampled check can miss changes between probes or after both periods.
  Check the waveform over the full interval with a transient when a delayed
  event is possible.
- With `flicker=yes`, clocked noise accepts typed OSDI 0.4 white and
  flicker KCL currents together. Power laws with `0 <= exponent < 2`
  use the existing 19 poles. Signed flicker with a declared power law
  uses the magnitude of the power. Tables and flicker without parameters use a
  separate nonnegative fit from `max(1/tstop, 1e-9 fmax)` to `fmax/4`.
  Fit error above 0.5 dB gives exit 5. An invalid PSD at
  qualification gives exit 3 and at runtime gives exit 5. Zero contributes
  no noise. The pinned PSP103 and BSIM4 paths retain their source order.
- Clocked BSIM4 supports FNOIMOD=1 and a centered gate difference for
  TNOIMOD=2. Use frequencies through `fmax/10` and keep `2π fmax τ <= 0.1`.
  The unclocked Wiener path refuses this pair. Crossing and terminal noise
  adjoints give exit 5 for this pair and require smooth TR-BDF2 intervals.
- For the 1 MHz chopper fixtures, use average readout at 1 and 10 kHz.
  The ideal multiplier agrees with the square-wave fold within 0.1 dB.
  Both SKY130 and SG13G2 pass periodic-noise qualification with fixed
  drain–source polarity on each pass device. Including pass-device flicker,
  total PSD agrees with the quasistatic ngspice-47 reference within 0.04 dB
  for SKY130 and 0.001 dB for SG13G2 on both the 1 ns and 0.5 ns meshes.
  PSP103 encodes orientation in `sigVds * MULT_i * Sfl`. Zams uses the
  magnitude for flicker power. These checks do not cover coherent
  folding of signed amplitudes when a device's `Vds` crosses zero and
  changes sign within one switching period. See the
  [chopper measurements](../crates/zams-cli/tests/v0300/CHOPPER.md).
  There is no dedicated chopper mode. The 1% kT/C check applies separately
  to integrated sampled RC noise.
- Driven shooting PNoise compares every output bin on successive meshes.
  With smooth drives, Zams halves the step until the spectra agree within
  2% or a refined mesh reaches 65,536 intervals. With drive breakpoints,
  a change above 2% fails immediately because switching can make the error
  nonmonotonic. Reduce the `.tran` maximum step if the check fails.
  Sampled flicker uses the Nyquist band of the original mesh throughout
  refinement. Its widest interval sets that band.
- Driven periodic noise totals default to white sources. Zams warns when
  excluding model flicker. Use `--flicker` or `flicker=yes` on `.pnoise` or
  `.hbnoise` to include it. With model flicker, HB supports totals only.
  Explicit typed flicker sources and autonomous phase spectra with flicker
  require opt-in. Noise gradients with resistor flicker are unsupported.
- For a LAPLACE pole at the origin, provide feedback for a regular DC
  operating point. Lossy coupled lines need a common modal basis for
  transient analysis.
- Autonomous PSS shooting verifies the orbit on a second mesh with twice
  as many intervals. The refined mesh has at least 256 intervals and
  scales with the estimated period divided by the `.tran` maximum step.
  Autonomous PSS and free-running HB check for unstable transverse modes.
  The separate autonomous HB Floquet check limits storage
  for sparse charge maps on each refined mesh to 256 MiB. If it reports
  `autonomous Floquet refined mesh memory limit`, simplify the circuit
  before retrying the analysis.
- For periodic RF, OSDI 0.5, or checkpointed sensitivity workflows, check convergence
  against a simpler reference. Halve the maximum time step or increase the
  harmonic count and compare the quantity you intend to report.
- A 1 fs tick requires matching simulator precision. Keep the event log with
  its XWF2 recording to reproduce a mixed-signal export. `wave query` returns stored rows.
  `wave find` interpolates crossings between them. Narrow spikes between
  saved grid points can be missed. See the
  [co-simulation guide](cosim.md).

## External digital controllers

The [Celox runner](cosim.md) executes zero-delay SystemVerilog and Veryl
RTL and requires `ZAMS_COSIM_RUNNER_V4`. It supports wide four-state logic,
binary64 carriers and Norton contributions. Celox accepts one direct scalar
electrical driver per pad. See [EEnet bounds](cosim.md#supply-aware-eenet-pads).
Raw bidirectional wires and VPI synchronization remain Xezim/Icarus
features.

Verilator DPI pins are two-state. Native X and Z drives can collapse to zero.
Schema v2 release impedances and X sensing require the corresponding
[explicit DPI masks](cosim.md#choose-a-digital-backend) or a
four-state backend.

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

## Measured channels and statistical eyes

- AC, SP, noise and harmonic balance warn when the sweep or retained
  harmonics exceed an nport file's highest frequency. Driven HB noise includes
  the largest offset above the highest retained tone. Check
  `NPORT_OUT_OF_BAND` in JSON diagnostics and use wider-band data to verify
  extrapolated values. Two-tone HB rejects bins outside the fitted band.
- Nport transient source bandwidth must fit inside the measured band.
  A smaller integration step cannot supply missing high-frequency data.
  Resolve flight times with less than half a cycle between adjacent
  samples and include DC or enough low-frequency data to extrapolate it.
  For a uniform lossless line with equal port references, the automatic
  fit can recover the flight time and impedance mismatch. Its step
  response includes the prompt reflection and subsequent round trips.
- For delayed rational nports and unequal reflection paths the simulator
  lands on source arrivals and limits the step to one sixteenth of the
  shortest positive PULSE or PWL interval. For reflection-free rational
  nports with one positive flight time per active input, the simulator
  interpolates launches and drives the filter at both ends of each step.
  With reflections or multiple flight times from one input, delay history
  uses cell waves weighted one third at the start and two thirds at the
  end. Supplied energy uses those weights before squaring each wave.
  Regenerate checkpoints made with the earlier endpoint history.
- A finite-band test can reject inconsistent data but cannot establish
  causality outside the file. A subtracted Kramers–Kronig check on the
  original samples accounts for both missing tails and estimates local
  quadrature error around resonances. It needs at least
  six samples. `nport_noncausal` indicates inconsistent phase.
  `nport_fit_residual` indicates excessive fit error. If both checks
  fail on unclipped samples, phase takes precedence when the inconsistency
  persists on every other frequency sample.
  For clipped data, `clip_distance` gives the largest Frobenius distance
  from a raw matrix to its projection. Broad clipping can make a causal
  fit impossible.
- Dispersive scalar line fits start at two cycles per flight and are
  refitted and verified for faster sources. Nonmodal coupled transients
  use 32 lumped loss blocks separated by lossless modal flights.
  To limit interpolation error across the cascade, the solver caps the
  step at 1/128 of the shortest source transition. For sampled PWL data
  it estimates the transition time from the signal swing divided by
  the maximum slew rate. Check convergence against the distributed AC
  response for electrically long traces.
- Statistical eyes use a fixed clock and 2048 voltage bins. Record at
  least 68 UIs in one run (32 million phase samples maximum). With
  `6 RJ + DJ/2 <= UI/2`, integration covers at least ±12σ. Explicit
  BER targets require ≥64 symbol transitions and BER ≥ `1e-15`.
  Tail estimates depend on the recorded transitions.

## Liberty and IBIS

Use a qualified deck for signoff. Built-ins use MOS1. Missing crossings,
CCS charge error above 1%, nonmonotone IBIS data or load-line error above
2% fail the run. See [limits](../crates/zams-cli/examples/characterization.md#limits).

## EM and thermal signoff

[Wire checks](emir.md) require original geometry, limits and a resolved transient to pass. Missing data gives `UNKNOWN` unless a violation proves `FAIL`.

## Variation and device ranking

WCD requires a smooth local boundary. A second region, a nonmonotone ray,
a failed solve or insufficient confirmation can produce exit 5. Inspect
`reason` for `unmodeled_region`, `non_monotone`, `curved_boundary` or a
sampling diagnostic. WCC uses at most 32 updates and 160 deterministic
sphere samples. A worse audit point makes the result inconclusive.
These finite audits cannot prove global optimality.

DC mismatch groups independent perturbations on disjoint device paths.
Ambiguous changes and paired solves fall back to individual draws. Process
and unowned draws remain separate. Campaign device ranking requires a DC
or AC scalar probe and declines transient or process-only rankings. For
10,000 independent trials, small differences in measured absolute
correlation (about 0.04 or less) can reorder neighboring contributors.

Sequential stopping applies to `study mc` with ordinary sampling.
`--auto-stop` excludes `--high-sigma` and `--scaled-sigma`. See the
[sequential yield contract](schemas.md#sequential-joint-yield).

## Device lookup tables

For a device with explicit width and length, drive gate and drain with the
two nested DC sources. Sweep length and source-to-body bias via parameters.
For example, use `.dc VG 0.6 1.2 0.3 VD 0.4 0.8 0.4`, `l={len}` and
`VB 0 b {body}` with the source at ground.

```sh
zams dc --gm-id --netlist mos.sp --instance M1 --set len=500n,1u --set body=0,0.2 --lut-axes L=len,VGS=VG,VDS=VD,VSB=body -o nch.mat
```

With `.options scale=1u` and `l={len}`, use `--set len=0.5,1` for the
same lengths. A parameter in metres also works with `l={len*1e6}`.
The mapped length must match the device in the same units across the grid.

Each of L, VGS, VDS and VSB needs at least two distinct values. Include
zero VSB for pygmid's default. The combined grid is limited to 4,000,000
samples per corner. The nested DC sweep retains its own point limit.
Keep temperature, finger count and width fixed. Missing or nonfinite
values prevent publication. Repeated `--corner NAME=FILE` options select
SPICE includes. The first uses the requested path and later corners add
their name before the extension, for example `nch_ss.mat`.

The first variable is a MATLAB Level 5 struct named after the output stem,
adjusted to form a valid identifier (for example, `nch-1.mat` gives `nch_1`).
L varies fastest, followed by VGS, VDS and VSB. L and W are in micrometers
and TEMP is the selected device's setup temperature in kelvin. For MOS1,
`temp` overrides the ambient temperature and `dtemp`. Without `temp`, the
device uses the ambient temperature plus `dtemp`.
W includes the instance multiplier (`w * m`).
VGS, VDS and VSB follow device polarity. Positive VSB means reverse
body bias for either polarity. For a grounded PMOS source, use
`VB b 0 {body}` with positive `body` for reverse bias. With `VB 0 b {body}`
the same positive values appear at negative VSB.
ID, VT, VTH and VDSAT follow the device polarity convention. A depletion
NMOS can have negative VT and reverse bias can give negative ID.
Use pygmid queries `ID_W`, `GM_GDS` and `CGG_W`.
Compare FT against GM divided by 2π CGG at grid points, since interpolating
the ratio and dividing interpolated values can differ. INFO describes CGG
overlap treatment. For PSP103, the model's `cgg` covers the intrinsic
gate only. The exporter uses the gate diagonal of the terminal capacitance
matrix for `CGG` and `FT`, including overlap, fringe and all parallel copies.
The exporter accounts for the output conventions of
BSIM4 ECL, PSP103, BSIM-BULK and BSIMSOI. For other native models, verify
that ID, VT and VDSAT are signed and GM, GDS and CGG include the instance
multiplier. Noise fields STH and SFL are absent, so `gamma()` and
`fco()` are unavailable. With `-o nch.npy`, read the field-first float64
array using the field order and axes in `nch.axes.json`.
