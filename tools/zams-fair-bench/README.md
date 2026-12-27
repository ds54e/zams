# Zams fair bench

This independent Cargo workspace uses only the Rust standard library. Run the
following from the repository root with release builds of `zams` and a KLU-capable
`ngspice` on `PATH`. The example uses a public comparator transient and illustrative
accuracy limits.

```sh
cargo build --manifest-path tools/zams-fair-bench/Cargo.toml --offline --release
bench="${CARGO_TARGET_DIR:-tools/zams-fair-bench/target}/release/zams-fair-bench"
"$bench" --netlist crates/zams-cli/tests/comparator.sp \
  --zams zams --presets cx,ax,mx --threads 1,4,8 \
  --ngspice ngspice --ngspice-threads 8 --reference cx-8t \
  --runs 4 --probe 'v(out)' --threshold-v 0.5 \
  --max-mv 5 --rms-mv 0.1 --max-ps 1 \
  --json results.json --markdown results.md
```

Use `--help` for all switches. Choose new paths for report files. Omitting the
two output options sends `zams.fair-bench/1` JSON to stdout and Markdown to
stderr. Only a successful exit publishes a valid comparison. Treat any nonzero
exit as a failure. The first failing case stops the benchmark.

## K1–K6 ABBA3 scoreboard

The independent [scoreboard](k1_k6_scoreboard.py) uses the Python 3.9+
standard library. Run from the repository root. Start by checking the pinned
input files and the planned commands without running Git or either simulator.
Use new paths for decks and reports.

```sh
board=tools/zams-fair-bench/k1_k6_scoreboard.py
python3 "$board" --dry-run --threads 1,4,8 --deck-dir fixtures \
  --out-json plan.json --out-md plan.md
```

For a version comparison on a quiet host, set `CANDIDATE` and `REFERENCE` to
the two Zams executables. Use matching build profiles and keep CPU affinity
and cache policy fixed. On EC2 the harness reads the instance type from DMI
when available. You can also set `AWS_INSTANCE_TYPE`, `AWS_REGION` and
`AWS_AVAILABILITY_ZONE` explicitly. It makes no metadata service requests.

```sh
python3 "$board" --zams-bin "$CANDIDATE" --baseline-bin "$REFERENCE" \
  --pairs 3 --threads 1,4,8 --out-json board.json --out-md board.md
python3 "$board" --zams-bin "$CANDIDATE" --baseline-bin ngspice \
  --ngspice-mode klu --threads 1,4,8 --out-json klu.json --out-md klu.md
```

Omitting `--baseline-bin` runs the candidate on both sides for a smoke
check. Ratios between identical binaries measure noise. Use `--cases K1,K4`
to select workloads. The defaults are all six and `--threads 1,4`. For
development set `CARGO_TARGET_DIR` to the directory containing
`release-fast/zams` or set `ZAMS_BIN` to the executable. The following
command then includes the live six-case test.

```sh
python3 -m unittest discover -s tools/zams-fair-bench -p 'test_*.py' -v
```

### Scoreboard workloads

| Case | Native Zams work per A or B | Checks on every run |
|---|---|---|
| K1 | 64 × 64 PEX mesh with grounded and diagonal capacitances | Mid-grid and far-corner 0.5 V crossings in order, final settling |
| K2 | 4 × 16 array of 6T cells, eight selected writes with seeded access-width variation | Initial DC operating point, differential writes, dormant columns and unselected row, latency from the bitline midpoint, fraction within 57.5 ps |
| K3 | 1 MHz buck switch, freewheel diode and LC filter | Startup crossing, overshoot, last two cycles and final peak-to-peak ripple |
| K4 | Coupled package inductors feeding 8 × 8 supply and return grids with nine pulsed sinks | Peak IR drop, ground bounce, differential rail loss and recovery |
| K5 | Two-tone QPHB at 1 and 1.1 GHz followed by a passive two-port SP sweep | Gain and both IIP3/OIP3 intercepts against the matched cubic amplifier, all four complex S entries against the RC network equations |
| K6 | Event-mode co-simulation with the included Python V4 clock buffer, a loaded pad and CMOS inverter | Initial state, all 20 clock, drive and receiver transitions, propagation delays and final voltage |

K1 tests the observable response of a mesh eligible for solver optimization.
The scoreboard makes no claim about which internal reduction ran. K2 reports
an empirical yield on eight synthetic samples with seed 44. Native K6 needs
a temporary directory that permits executing the Python peer. Its launch
and handshake count toward the wall time.

An ngspice baseline selects common transient decks on **both** sides. In
this mode K5 measures the two-tone spectrum by a coherent DFT over the second
10 ns beat and drives both directions of the passive two-port at 1 GHz.
K6 drives the pad through 50 Ω and checks every inverted crossing. Compare
timings only for matching analyses and deck hashes. Dry runs infer ngspice
from the executable name. Live runs check the version banner. The optional
`--ngspice-mode klu` requires confirmation in every solver log.

### Scoreboard methodology

Each `--pairs` unit is **A B B A** with A the baseline. Three blocks give
six fresh processes per side and thread count (six two-process groups for
native K5). There is no warmup or outlier removal. Each side runs in a new
directory with `LC_ALL=C`, the requested OpenMP budget and dynamic teams
disabled. Zams transients use `cx` and accepted steps. Timing includes
ngspice control adaptation, process launch, simulation, output and exit.
Grading happens outside the timer. The default `--timeout` is 120 seconds
per A or B. The median of adjacent A/B ratios estimates speedup. Quartiles
use linear interpolation at `(n−1)p`. The 95% percentile interval resamples
whole ABBA blocks 4,096 times with seed 44. One block gives only the observed
paired range. Short runs give limited evidence about timing noise.

The first A is the fixed accuracy reference. For transients, the peak error
over all probes uses linear interpolation on the union of both grids.
Relative error divides by the largest absolute reference voltage. Peak
limits in K1–K6 order are 1, 2, 5, 0.5, 1 and 1 mV. Additional limits are
0.5 ps for delays and crossings, 1 ns for buck startup, 1 mV for voltage
metrics, 0.05 dB for RF levels, 0.0005 per S component and exact yield.
Metric relative errors divide by the larger absolute value, with zero for
two zeros. Native K5 and K6 report the largest absolute metric error with
its metric name and the largest relative metric error.

Every repetition and thread count on each side must match its first result
hash. The hash covers the transient grid and all binary64 taps, the RF
metrics or the event log, trajectory hash and final voltage. A missing 1T
or 4T row leaves the cross-thread check unmeasured. An error, timeout,
invalid result or failed gate stops the suite before either report is
published. Without output paths the harness sends the version 1 scoreboard
JSON to stdout and Markdown to stderr. Read `schema` for the format ID.
JSON retains exact child argument lists, wall samples in ns, output and
binary hashes, versions and host information. The Git SHA describes the
harness checkout. Optional `--zams-commit` and `--baseline-commit` identify
declared source revisions for the executables. Retain the build logs.

## Selecting a suite

`--suite core` is the default. It runs the original comparison on one user deck
or imported waveforms. `--suite commercial` builds five deterministic SPICE
decks in a temporary directory. The binary embeds the models and circuit
fragments at build time. No PDK, network access or random seed is needed.

To check cross-thread reproducibility at zero error, use the release binary above.

```sh
"$bench" --suite commercial --zams zams --presets cx --threads 1,4 \
  --runs 2 --max-ps 0 --json commercial.json --markdown-out leaderboard.md
```

`--suite v0430-engines` selects the last three decks in the table. For example,
compare Zams against ngspice KLU on one thread with explicit error limits.

```sh
"$bench" --suite v0430-engines --zams zams --presets cx,ax --threads 1 \
  --ngspice ngspice --ngspice-modes klu --reference ngspice-klu-1t \
  --runs 2 --max-mv 0.1 --rms-mv 0.01 --max-ps 0.05 \
  --json engines.json --markdown-out engines.md
```

To compare sparse LU policies, add `--zams-sparse-lu-mode cross-stage` to
that command for run A. Repeat it with `--zams-sparse-lu-mode stale-lu-gmres`
or `--zams-sparse-lu-mode full`, add `--baseline-json engines.json` and choose
new output paths. The paired ratios compare each preset to ngspice KLU.
The A/B summary compares each case to its own baseline median.

The option requires `--zams` and passes `--sparse-lu-mode` to every Zams
invocation. Only explicit selections add `zams_sparse_lu_mode` to the JSON
top level and Markdown header. This setting can differ between runs.
The row's `mode` still identifies the Zams preset or ngspice solver.

`--suite all` runs core, then the five commercial decks, then the three engine
decks. Timed runs of `all` require `--netlist` for the core deck. Custom probes,
timing thresholds, codes and bits apply only to core. Each deck gets its own
reference waveform, parity checks, alternating pairs and statistics. Voltage
and timing **error limits** apply to every deck. Set them explicitly for
comparisons between solvers.

### Seeded PEX meshes and pre-master-48

`--suite pex_mesh` runs an independent size sweep. Select a subset with
`--mesh-tiers schematic,medium,large` (the default) or use `--mesh-tiers smoke`
for a quick check. For example, with a KLU-capable ngspice-47 on PATH, run

```sh
"$bench" --suite pex_mesh --mesh-tiers smoke --runs 2 \
  --zams zams --presets cx --threads 1 --profile \
  --ngspice-47 ngspice --ngspice-modes klu
```

For a 16-thread comparison, set `NG47` and `PRE48` to the executables and
`PRE48_COMMIT` to the full 40-hex source commit used to build pre-master-48.
Use the actual patch files in application order. Omit the patch flags for
an unpatched build.

```sh
"$bench" --suite pex_mesh --mesh-tiers large --seed 44 \
  --zams zams --presets cx,ax --threads 16 --profile --runs 4 \
  --ngspice-47 "$NG47" --ngspice-pre48 "$PRE48" --ngspice-modes klu \
  --ngspice-pre48-commit "$PRE48_COMMIT" \
  --ngspice-pre48-patch 01-load.patch --ngspice-pre48-patch 02-solve.patch \
  --reltol 1e-5 --abstol 1e-13 --json mesh.json --markdown mesh.md
```

| Tier | Workload | Grid | RC nodes |
|---|---|---:|---:|
| smoke | `pex_mesh_smoke` | 4 × 4 | 16 |
| schematic | `pex_mesh_schematic` | 12 × 12 | 144 |
| medium | `pex_mesh_medium` | 32 × 32 | 1,024 |
| large | `pex_mesh_large` | 128 × 128 | 16,384 |

The grids require no PDK. A 5 Ω driver feeds one corner. Each horizontal
and vertical link is resistive. Each node has a grounded capacitor and each
cell has one diagonal coupling capacitor. The unsigned 64-bit seed (default
44) controls link values, node loads and diagonal orientation in row-major
order. Use `pex_mesh::generate(tier, seed)` to reproduce the default deck.
The tests pin SHA-256 for all four tiers. Baselines check both the timed
and tight reference deck digests, including seed and tolerance cards.

Timed cases share `.options reltol=1e-5 abstol=1e-13 vntol=1e-9` by default.
The harness also passes the requested `--reltol` to Zams to override the
`mx` preset floor. The deck requests a 1 ps maximum step. Presets can apply
different step policies. Every mesh requires `--zams`. One separate, untimed
1T `cx` run uses the same components, a 0.5 ps step and the tighter of the
requested tolerances and `reltol=1e-7 abstol=1e-15`. Every waveform, including
the case selected by `--reference` for timing, is graded against this trace.
JSON records the accuracy settings under `accuracy_reference` on each row.
The far-corner voltage must start near ground, cross 0.5 V once between
400 ps and 1.5 ns, and finish above 0.99 V at 2 ns. The maximum sample gap
is 20 ps. Mesh error limits default to 1 mV peak, 0.017 mV RMS and 1 ps.

For `large` only, `cpu_regime_gates` compares each native 16T Zams case to
each native 16T ngspice case. Each available timing basis gets its own
ratio of medians, Zams divided by ngspice. At most 5× is `COMPETITIVE`,
above 5× through 20× is `SOLVER_TRACK_RESPONSE`, and above 20× is
`DOCUMENTED_NON_GOAL_QUOTED_BASIS`. Both cases must have worst-run RMS
at most 17 µV against tight `cx`. Even if `--rms-mv` allows higher error,
the verdict stays null above 17 µV. An absent timing basis has no comparison.
The library helper `CpuRegimeGate::evaluate(gap_x, worst_rms_uv)` uses
unrounded inputs in these units.

### K7 RF and transient noise

The three PDK-free suites are opt-in. Each accepts the same comma-separated
`--mesh-tiers` as `pex_mesh`, defaulting to `smoke`. The library exports
`k7::coupled(tier)`, `k7::lna(tier)` and `k7::trannoise(tier, noise)`.
Use `pex_mesh::Tier` and `k7::Noise`. All three generators stitch three
metal layers with staggered vias, ground capacitances, lateral coupling
and vertical coupling across the dielectric.

| Tier | Sections per RF track | K7a resistors | K7b resistors | K7c resistors | K7c MOS1 devices |
|---|---:|---:|---:|---:|---:|
| smoke | 4 | 34 | 36 | 71 | 8 |
| schematic | 16 | 118 | 120 | 547 | 24 |
| medium | 128 | 902 | 904 | 3,697 | 64 |
| large | 1,024 | 7,174 | 7,176 | 57,793 | 256 |

From the repository root, use the bench binary built above and a matching
Zams executable. The last command exercises the noiseless transient.

```sh
"$bench" --suite k7a --zams zams --threads 1,4 --runs 1
"$bench" --suite k7b --mesh-tiers smoke,large --zams zams --threads 1,4 --runs 1
"$bench" --suite k7c --zams zams --threads 1,4 --runs 1 --profile
```

**K7a** drives four 50 Ω ports. P1/P2 and P3/P4 form the near and far
pairs. The harness runs `sp --mixed-mode`, verifies differential transmission
and coupling, and checks all 16 single-ended and 16 mixed-mode complex entries.
**K7b** connects two 50 Ω ports through DC blocks to a biased NMOS cascode
with a PMOS load. The final positional `1` on the `.sp` card enables noise
in Zams 0.43.0. This release rejects both `noise=1` and `sp --noise`.
Each 100 pF DC block has about 159 Ω reactance at 10 MHz. The harness
requires `|S21| > 1` at mid-band (zero-based sample 100, about 456 MHz)
and at the peak over all 200 points. Markdown prints both magnitudes and
the peak frequency. JSON records `s21_midband`, `s21_peak` and `s21_peak_hz`
under `accuracy`. The harness also checks NF, NFmin, Rn and complex Gamma_opt
(SOpt). The CSV exposes these derived parameters and stability metrics,
without the internal Cy matrix.

The RF adapter requests `--start 10000000 --stop 20000000000 --points 200
--scale log`. A standalone `.sp dec 60 10meg 21g` card also yields 200 points,
ending near 20.73 GHz because DEC specifies points per decade. For identical
endpoints use the adapter settings. The harness checks every frequency,
column and finite binary64 value, including signed zeros, across workers
and repeats. RF uses `sp-1t` as the default reference when available, then
the first selected thread count. Transient presets, profiling and voltage
budgets do not apply. RF accuracy records the grid and table width. Voltage
and timing-error deltas are null.

For a V13-1 comparison on an eight-thread host such as c8a.2xlarge, run the
same suite, tier and worker counts on both binaries. Repeat with `k7b` and
distinct report paths. Each report includes deck and executable SHA-256
digests. K7 `output_sha256` hashes the checked row-major values as little-endian
binary64, including frequency or time. Compare these hashes across versions
separately from the within-run bit checks.

```sh
"$bench" --suite k7a --mesh-tiers large --threads 1,8 --runs 4 \
  --zams "$BEFORE" --json k7a-before.json
"$bench" --suite k7a --mesh-tiers large --threads 1,8 --runs 4 \
  --zams "$AFTER" --baseline-json k7a-before.json --json k7a-after.json
```

**K7c** drives pairs of coupled traces with staggered CMOS inverter inputs
on a distributed supply. The last receiver must fall through 0.6 V once in
1 ns. In the first 80 ps the receiver swing must exceed 1 µV for a noisy
run and stay at or below 1 µV for the noiseless run. The harness requires
different traces across modes. Select
`--k7c-modes noiseless,wiener,clocked-white,clocked` or any subset.
The default is `noiseless`, with `cx` for native Zams.

Zams 0.43.0 accepts the noiseless MOS1 deck in `sim`. Its CLI requires
a noise clock for seeded runs and rejects MOS1 transient noise. Use the
[external solver example](K7.md) to run all four modes with the same
solver build. K7c appends `Noise::args()` after the usual `DECK OUTPUT THREADS`
arguments for `--command`. It applies bit parity to every command case and
repeat within each mode and tier. Keep the executable and settings fixed.
Native profiled runs and the example also check the 16-hex-digit
`trajectory_hash` over all accepted solver states and jumps. A missing
or changed hash within a parity group fails the comparison.

| Mode | Additional arguments | MOS1 model |
|---|---|---|
| noiseless | none | KF = 0 |
| wiener | `--noise-seed 44` | KF = 0, unclocked SpiceTrap Wiener increments |
| clocked-white | `--noise-seed 44 --noise-fmax 5e10` | KF = 0, white currents held for 10 ps |
| clocked | `--noise-seed 44 --noise-fmax 5e10 --noise-flicker` | KF = 1e-25, AF = 1, white and 1/f currents held for 10 ps |

Select both `clocked-white` and `clocked` to check the effect of MOS1 KF
at the same seed and clock. For each case and tier, the harness compares
`v(out)` at the 100 clock boundaries from 10 ps through 1 ns, using linear
interpolation between samples. The peak absolute difference must exceed
1 µV. Both rows report this difference as `flicker_peak_uv`. A single
clocked mode runs independently and omits the paired check.

For the **V13-2 profile gate**, an instrumented solver can emit one
`serial_resistor_draw_s=SECONDS` line on stderr for each noisy solve.
Measure only serial resistor draws inside the reported solve phase. Include
`solve_only_s=SECONDS` for a command or use native `--profile` startup timings.
The JSON records the samples, the median of per-run percentages and
`v13_2_gate`, true at or above 10%. Missing attribution leaves the gate null.
The stock solver reports no separate resistor timer. Subtracting noiseless
wall time would include other changes in stepping and device evaluation.

### Existing generated workloads

| Workload | Crossing level | What the harness checks on every trace, including the reference |
|---|---:|---|
| `emir_rc_mesh_1k` | 0.97 V | A 32 × 32 grid with 64 pulsed sinks. Two crossings, minimum in [0.940, 0.965) V, peak below 1.005 V and recovery within 2 mV of 1 V from 6 ns. |
| `sram_array_bank` | 0.6 V | Sixteen 6T cells share a differential bitline pair. The selected cell starts above 1.1 V, switches once in [2, 2.5) ns and stays within 50 mV of ground from 3 ns. |
| `pmic_buck_switch` | 1 V | A 1 MHz switch and catch diode drive an LC filter. One startup crossing. Final ripple in [0.25, 0.45) V peak-to-peak within a 1.8–2.6 V envelope. The last two cycles' extrema differ by less than 20 mV. |
| `rf_mixer_twotone` | 0.45 V | A diode mixes 10 and 13 MHz tones. Expect 22 crossings, 3 and 23 MHz mean-square voltages in [250, 400) × 10⁻⁶ V² and a 20 MHz second harmonic in [60, 150) × 10⁻⁶ V². |
| `coupled_bus_rlc` | 0.5 V | Two aggressors switch before the middle line. Its peak absolute crosstalk through 2 ns is in [0.12, 0.25) V. Its single crossing lags the input midpoint at 2.05 ns by [80, 150) ps. |
| `pex_rc_mesh_3d` | 0.5 V | A 55 Ω driver feeds four 12 × 12 layers with alternating routing directions, staggered vias and coupling capacitance. One far-corner crossing in [310, 340) ps and settling within 1 mV of 1 V from 1.5 ns. |
| `power_grid_emir_mesh` | 0.98 V | Two bursts of 9 and 16 sinks load 16 × 16 supply and return grids. Four crossings, minimum supply in [0.94, 0.95) V, peak ground bounce in [32, 39) mV and both rails recovered within 2 mV from 3.6 ns. |
| `rf_coupled_rlc_bus` | 0.5 V | Three lines of ten RLC sections with mutual inductance and capacitive coupling. The middle line sees [0.16, 0.24) V peak crosstalk before switching, crosses once in [1.11, 1.16) ns and rings to [1.15, 1.20) V. |

The harness checks the three engine decks against pinned SHA-256 digests before
timing. Reports include each `deck_sha256` and baselines must match it. For
imports the digest identifies the expected deck. Existing `commercial` baselines
still apply. Generate a new `all` baseline for the nine workloads.

`power_grid_emir_mesh` also requires `v(bounce)` in CSV and RAW files. Both probes monitor
the loaded corner opposite the pads. Reports give the worst drop from 1 V
(`ir_drop_mv`) and maximum return voltage (`ground_bounce_mv`). Peak and RMS
errors each take the worse of the two rails. Crossings use `v(out)`.

All generated transient decks measure `v(out)`. Each trace must cover zero through the
specified stop time and stay between −0.1 V and 3.5 V throughout the run.
The maximum sample gap is 8 ns for the mixer, 100 ns for
the buck, 20 ps for 3D RC and PEX meshes, 30 ps for the power grid, 5 ps for the RF bus
and one sixteenth of the duration for the other decks. The mixer
uses linear interpolation at 256 equally spaced points on [0, 1 µs) and
evaluates the selected DFT bins with single-sided energy `2 |X[k] / 256|²`.
These envelopes check the synthetic circuits' behavior. They are independent
of the pointwise, RMS and crossing budgets.

For multi-deck `--csv` imports, put `{workload}` in each path, for example
`--csv ref 1 'archive/{workload}.raw'`. The harness substitutes the ID in
the table, or `core` for the user input in `all`. Command wrappers receive
a generated file named `<workload>.sp` with that ID on its title line.

## Reports and provenance

`--markdown-out FILE` and `--markdown FILE` select the same create-only
destination. The JSON schema remains `zams.fair-bench/1`. It adds `suite` and
`host`. Read `results` in workload order, keyed by `(workload, name)`. Each
row records the effective `probe`, `threshold_v`, `binary_sha256` and
`accuracy_gate`. The top-level signal settings describe core defaults or
overrides. The schedule in `order` repeats for each workload. Both formats
show PASS only after every run passes. A failed gate stops the suite with a
nonzero exit and a diagnostic before either report is written.

The harness resolves and hashes each timed executable before timing. Native
version probes also run outside the timer. The named ngspice adapters check
the version banner and keep parity groups separate for each build. Local
results include `provenance` with `engine_version` when available,
`engine_commit` (optional `--zams-commit`, required for pre48), ordered
`applied_patches` with filename and SHA-256, and `origin.kind=measured_local`.
The harness hashes supplied C patch files verbatim. It cannot infer or verify
which patches or commit produced the executable. Retain the build log.
Imported waveforms have null provenance and timings. A
command's digest covers the wrapper itself. Record any downstream binaries
and libraries separately. Imports have a null digest. Host data includes OS,
architecture, available parallelism and the CPU model from `/proc/cpuinfo`
when available. Optional AWS labels come from `AWS_REGION` (fallback
`AWS_DEFAULT_REGION`), `AWS_AVAILABILITY_ZONE` and `AWS_INSTANCE_TYPE`.
On Amazon EC2, the DMI product name supplies a missing instance type when
readable. The harness never queries the instance metadata service.

### Citing external GPU results

Append `--published NAME WORKLOAD SOLVE_S E2E_S SOURCE NOTE` once per
citation. Supply seconds for the phases actually published and `-` for
an unavailable value. At least one time, a source and a note are required.
Identify the GPU, workload differences and timing scope in the note. For
example, a solve-only citation can use
`--published GPU large "$QUOTED_SECONDS" - "$PAPER" "$HARDWARE_AND_SCOPE"`.
Each entry appears in `published_quotes` and a separate Markdown table
labelled **published, not measured**. Citations are excluded from cases,
scheduling, speedups, waveform checks, CPU decisions and A/B regressions.
They cannot supply a reference or count toward the two-case minimum.
Use `--command` for a GPU simulator executed locally with a fresh waveform.

### Comparing two reports

Use the `commercial.json` from the example above as run A. Run B with the
same workloads and cases. This example allows up to a 5% increase in median
wall time for **each** timed row, including the reference.

```sh
"$bench" --suite commercial --zams zams --presets cx --threads 1,4 \
  --runs 2 --max-ps 0 --baseline-json commercial.json --max-regression-pct 5 \
  --json current.json --markdown-out comparison.md
```

Omit `--max-regression-pct` to report changes without enforcing a time limit.
The limit must be finite and nonnegative. It requires a baseline and at least
one timed case. An increase above the limit fails before either output is
published. The diagnostic identifies the workload, case and both medians.
The usual waveform gates still apply.

The Markdown **A/B Delta Summary** and JSON `delta_summary.rows` follow B's
workload and case order. With A and B denoting the respective median times
in milliseconds, `regression_pct` is `100 × (B − A) / A` and `speedup_pct` is
the throughput gain `100 × (A − B) / B`. A change from 8 to 10 ms gives a
25% regression and a −20% throughput change. The gate uses the full
half-nanosecond resolution of medians from integer nanosecond samples.
Imports show null timings and percentages. Each error delta is B minus A
for peak voltage error, RMS error or maximum crossing shift. The shift delta
is null when neither run has crossings. The summary's `max_accuracy_delta_mv`
is the largest absolute change in peak voltage error across rows.

The baseline must be a passing `zams.fair-bench/1` report with exactly one
result for each `(workload, name)` pair and no extra pairs. The suite,
reference, adapter, mode, worker count, profiling setting, probe, threshold
and digital signals must match. A timed median must be positive. Missing
or duplicate rows and changes in crossing availability fail the comparison.
The harness reads the original `results` even if A contains its own summary.
Keep the core deck, models and host conditions comparable across runs.
Executable hashes and source paths may differ between builds.

## What the times mean

* `e2e_s` is the median full process wall time in seconds, including
  elaboration and teardown. `wall_ns` and `wall_ms` retain the raw samples
  and legacy statistics. `solve_only_s` is the median engine-reported phase
  in seconds. JSON preserves `solve_only_samples_s` in invocation order.
  If any phase is missing or zero, the median is null (a dash in Markdown).
  Setup is never estimated or subtracted from elapsed time.
* Zams reports `startup_timings.solve_ns` with `--profile`, including solver
  initialization. ngspice reports transient stepping via `rusage trantime`
  after initialization and before RAW export. Total analysis time includes
  setup and is ineligible. Phase boundaries differ across engines. Use the
  E2E values for whole-process comparisons.
* Each candidate gets a fresh, adjacent reference execution in each round.
  With reference A and candidates B and C, two rounds run `AB AC CA BA`.
  Use an even `--runs` for balance. The default is four. The reference row pools
  all its measured runs. No warmup or outlier is discarded.
* Timing starts before launching each process and includes simulator setup, deck
  parsing, model loading, solving, waveform output and process exit. It includes
  ngspice deck adaptation and any command wrapper. The harness reads and grades
  completed output outside the timer. OS and model caches may persist across
  processes. Keep binaries, models, machine load, CPU affinity and cache policy
  fixed and record them with the reports.
* JSON records the execution order, per-case wall times in integer nanoseconds,
  requested or declared worker counts and the selected reference. `cx-1t` is
  the default reference if enabled, followed by the first selected `cx` case.
  Use `--reference NAME` for any other golden case. Compare rows with matching
  worker counts to isolate solver differences. Thread settings describe worker
  budgets. Actual CPU utilization depends on the circuit and simulator build.
* Speedup is the median of paired reference/candidate ratios. Timing and ratio
  quartiles interpolate sorted samples at `(n-1)p`. IQR is Q3 minus Q1. Repeated
  rendering of the same observations is deterministic. Live times vary.

## Adapters

All timed cases for a workload use the same deck. The harness passes arguments directly
and sets `LC_ALL=C` and `OMP_NUM_THREADS` for each child. Use trusted decks,
binaries and model libraries.

* Outside K7a and K7b, `--zams EXE` runs `sim` with an explicit preset and thread count, selected
  voltage probes, `--wave-grid accepted` and binary `--raw-out`. Use
  `--osdi-override FILE` to pass a library via `--osdi FILE` to Zams only.
  `--profile` instruments **every measured Zams run**. Its five `startup_timings`
  fields appear in JSON, with medians in Markdown. Profile time stays in the
  wall measurement.
* `--ngspice EXE` runs `ngspice -n -b -r` on a temporary deck with the original
  title and body, requested `.save` signals and `set num_threads=N`. The
  control block runs the analysis, reads `trantime` and writes the RAW file.
  The working directory is the input deck's parent. Both `default` and `klu` run unless
  `--ngspice-modes` selects one. KLU adds `.option klu` and requires confirmation
  from the simulator. Use a single transient without `.control` or solver and
  thread overrides. Native output must contain only time and the requested
  signals. Remove additional saves such as `.save all`.
* `--command gpu 8 ./run-gpu` calls `./run-gpu DECK OUTPUT 8` for each timing.
  K7c appends the selected noise arguments.
  The two paths are absolute. The wrapper must launch a full simulation, wait
  for completion, write a fresh CSV or RAW file to OUTPUT and propagate failure.
  Include initialization, model load, transfers and export in the wrapper.
  If the engine reports a solve phase excluding setup, the wrapper can emit
  one `solve_only_s=SECONDS` line on stderr. Otherwise omit the line.
  The harness cannot verify work performed inside a proprietary executable.
* `--csv commercial 4 run.csv` imports an existing CSV or RAW with a declared
  thread count for accuracy only. Imports have no timing or speedup. With an
  imported reference, live cases alternate in forward and reverse order and
  have no paired ratios. Repeat `--command` or `--csv` with distinct case names.

## Accuracy contract

For transients use unquoted numeric CSV with a header such as `time_s,v(out),code`, or one
real SPICE3 transient RAW plot (ASCII Values or native-endian, point-major
binary64 Binary). Time is in seconds (`time` or `time_s`) and voltage in volts.
Signal lookup ignores ASCII case. All columns must be finite. Supply at least
two strictly increasing nonnegative times and matching start and stop times.
The endpoint and code-grid checks allow eight binary64 steps for rounding.
A tiny endpoint gap uses the nearest endpoint value.

* The voltage difference is piecewise linear on the union of both grids. Its
  peak occurs at a knot. RMS integrates its square exactly on each interval
  using `dt (a² + ab + b²) / 3` for endpoint errors a and b, then divides the
  integral by duration and takes the square root. Both errors use mV.
* All rising and falling transitions across `--threshold-v` (default 0.5 V)
  must agree in count, order and direction. Equality counts as high. Linearly
  interpolate each crossing on its own grid and take the largest absolute time
  difference in ps. With no crossings on either side the result is null.
  An explicit `--max-ps` requires a measurable crossing.
* `--code code` compares exact, nonnegative integer codes below 2^53 on matching
  sample grids. Alternatively, `--bits 'v(b2),v(b1),v(b0)'` decodes up to 64
  voltage bits, MSB first, at each waveform's rising probe crossings. Interpolate
  each bit at that instant and use the same threshold. At least one conversion
  and all N/N matches are required.
* Error budgets are inclusive and default to zero outside `pex_mesh`. Every repetition
  must pass. Reports show the worst value of each metric. The first reference
  waveform stays fixed. Within each native preset or solver mode every thread
  count and repeat must reproduce the exact binary64 bits of time and every
  selected signal, including signed zero. RAW header timestamps are ignored.
  Single-thread-count rows make no cross-thread parity claim.
