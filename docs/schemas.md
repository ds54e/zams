# Agent CLI JSON contracts

Use [zams.result/3](contract.md) with `--json`. Command-specific fields below
are under `summary`. Read the top-level status and exit code first.

## Deck compatibility

```sh
zams compat amplifier.scs --json
```

Use trusted decks. Checking sweep points can load native OSDI libraries.
The `dialect` is `spectre`, `hspice`,
`ltspice` or `spice`. A `status` of `supported` (exit 0) means validation
succeeded without solving. An `unsupported` report exits 3. An unreadable
root deck exits 3 with a `zams.result/3` error report containing an empty
`runs` array and a diagnostic naming the file.

`supported_idioms` lists recognized features. `unsupported_count` counts
unsupported entries in `cards`, including any unclassified input counted by
`silent_ignores`. Each entry gives the source `file`, one-based opening
`line`, logical `card` text, `status` (`supported` or `unsupported`),
`diagnostic` and `suggestion`. A nonpassive network can also include
`code` (`NPORT_NON_PASSIVE`), `data_file`, `frequency_hz` and `sigma_max`.

## zams.wave_summary/1

```sh
zams wave summary out.zwf --json
zams wave summary out.zwf --signals 'v(in),v(out)' --from 1u --to 4u --max-signals 2 --json
```

The input is an indexed Zams recording. Invalid options exit 2.
Invalid recordings and empty windows exit 3. On success, read these fields.

| Field | Meaning |
| --- | --- |
| `analysis` | Inferred from the axis label. `time_s` means `tran`, `frequency_hz`, `freq_hz`, `frequency` or `freq` means `ac`. Otherwise the first column is a `dc` sweep. |
| `t_start`, `t_end` | First and last recorded coordinates in the inclusive window, in seconds, Hz or DC sweep units. |
| `points` | Number of selected rows in one run. `--run N` defaults to 0. |
| `signals` | Array of statistics for columns after the axis. |
| `truncated`, `omitted_signals` | Whether eligible signals were dropped and how many. |

Each entry contains the recorded `name`, `min`, `max`, last sample `final`,
`rms`, `swing` (maximum minus minimum), `transitions` and `clipped_or_nan`.

On both print and accepted transient grids, `rms` uses the same time integral as
`wave meas`. Each finite segment with endpoint values `a` and `b` contributes
`dt * (a² + a*b + b²) / 3`. Divide the sum by the total segment duration
and take the square root. Sweeps and windows with no finite
segments retain the root mean square of the finite samples.

Transitions count mid-swing crossings with hysteresis at 47.5% and 52.5%
of the swing. A trace that begins at the midpoint counts its first departure.
A swing of 1e-9 or less gives zero transitions. The flag marks nonfinite
samples or overflow in the swing. The recording has no
analog clipping thresholds. Nonfinite samples are excluded from aggregates
and break adjacency. Unavailable or nonfinite numbers are JSON `null`.
Signal values are rounded to six significant digits for compactness. Use
`wave query --json` for full transient sample precision.

Without `--signals`, changing or flagged signals come first, then voltages
within each group, then recording order. An explicit list preserves its
order and restricts the omission count to that list. A bare node name like
`out` resolves to `v(out)` if there is no exact label. By default the command
keeps up to eight signals and drops trailing entries as needed to stay below
1,200 bytes including the newline. An explicit positive `--max-signals`
overrides both defaults. Token counts depend on the tokenizer and the data.

## zams.why/1

```sh
zams why deck.sp --live --json
zams why --netlist deck.sp --analysis tran --time 2u --live --json
```

Use the common JSON result for live diagnostics.
By default a live run executes every
active `.op`, `.dc`, `.tran`, `.ac` and `.noise` analysis. With none of these
cards, it solves the DC operating point. Use `--analysis` to select one
solve or `--time` to inspect a specific time. Live checks validate output
references and initial voltage constraints. A live check accepts one deck
point, including a card's own `.dc` sweep. Multiple points from `.step` or
`.temp` and decks without circuit elements return `refusal` with exit 3.
Static text inspection alone cannot establish a pass.

| `status` | Exit | Meaning |
| --- | --- | --- |
| `pass` | 0 | All requested solves completed. `causes` is empty. |
| `fail` | 3 or 4 | The deck failed to elaborate, violated a constraint or failed a solve. |
| `refusal` | 2 or 3 | Input, usage, unsupported analysis or resource limits blocked the requested check. |

On failure or refusal, `causes` contains one to three entries, in rank order.
Each entry has an integer `rank` starting at 1, a `category`, a numeric
`confidence` between 0 and 1, a `location` object with `file` and one-based
`line`, a `node_or_device`, a `summary` and a `suggested_fix`. Unknown lines
use 0 and unknown names use the empty string. A directive such as `.ic` can
appear in place of a device. Confidence describes the strength of the
diagnostic evidence. It is an ordering aid without statistical calibration.
Several drivers can contribute to one conflict.

Categories include `voltage_conflict`, `initial_condition`, `floating_node`,
`singular_matrix`, `model`, `invalid_passive`, `nonfinite`, `convergence`,
`undefined_parameter`, `missing_subcircuit`, `missing_source`, `include`,
`output`, `syntax` and `input`. Use the status and category for automation. Diagnostic
text and paths can vary across platforms.

## Corner extraction and replay

`study corner` writes `zams.corner/1` to `corner.json` or the path given by
`--out`. With `--json`, read `summary.results` in point and spec order.
Each entry records the input fingerprint, draw labels and independent
standard-normal coordinates, radius `beta`, measured `value`, signed margin
`g` (positive on the failing side), status and reason. Replay maps the labels
back to the current draw sites and applies the same correlation transform.
It recomputes the metric and margin and keeps the saved search verdict and
reason. Mandatory `.assert` checks apply at nominal bias, during the search
and confirmation, and at the replayed point. A violation yields FAIL (exit 1).
Unknown time resolution yields INCONCLUSIVE (exit 5) unless a failure is
known. A saved PASS cannot override either assertion result.
Use the same deck, probes, analysis, variation mode and point grid.

```sh
zams study corner --netlist amp.sp --analysis dc --probe 'v(out)' --extract wcd --spec 'v(out) > 0.4' --json
zams study corner --netlist amp.sp --analysis dc --probe 'v(out)' --replay corner.json --json
zams study corner --netlist amp.sp --analysis dc --probe 'v(out)' --extract wcc --beta 3 --spec 'v(out) > 0.4' --json
```

WCD estimates distance to the nearest failure boundary. A nominal violation
exits 1. Each spec has a separate proposal. Successful results include
`beta_search`, `beta_is`, `beta_width`, `p_hat`, `ess` and `confirmation_runs`.
The 4,096 confirmation trials use a separate seed. A result requires
`abs(beta_search - beta_is) + beta_width / 2 <= 0.2` and passing all audits.
WCC maximizes the signed margin on the requested sphere. A successful WCC
status means the search passed its audit. Inspect the metric against its spec.

## Deck-driven centering

Use `zams study center` to maximize the worst signed margin across corners.
This divider needs 0.42–0.58 V at the output as the supply varies.

```sh
cat > center.sp <<'SPICE'
Adjustable divider
.param rt=2200 vb=1
Vdd in 0 {vb+1m*(temper-27)}
Rhigh in y {rt}
Rlow y 0 1k
.op
.end
SPICE
cat > targets.json <<'JSON'
{"deck":"center.sp","analysis":"op","threads":4,
 "corners":[{"name":"cold","temp_c":-40,"params":{"vb":0.967}},
            {"name":"tt","temp_c":27},
            {"name":"warm","temp_c":75,"params":{"vb":1.002}},
            {"name":"hot","temp_c":125,"params":{"vb":1.002}}],
 "specs":[{"metric":"v(y)","min":0.42,"max":0.58}]}
JSON
cat > plan.json <<'JSON'
{"schema":"zams.center/1","design_axes":["rt"],"initial":[2200],
 "bounds":[[500,2500]],"grid_step":[0],"radius":0.25,"radius_min":0.00001,
 "max_steps":64,"max_evals":512,
 "surfaces":[{"spec_name":"deck:targets.json","surface_id":0,"beta":0,"gradient":[0]}]}
JSON
zams study center plan.json --json
```

Read `summary.center.center`. The verified `final` resistance is 1 kΩ.
The worst margin rises from −138.75 mV to +30 mV. Inspect `trace` for
rejected steps. Each corner solve counts against `max_evals`.

Resolve the targets file relative to the plan and the deck relative to
the targets file. Use one `deck:` surface with a zero for each axis in
`gradient`. Choose `op`, `dc`, `ac` or `tran` and set `min`, `max` or both
on a final probe or `.meas` result.

## Sequential joint yield

```sh
zams study mc --netlist amp.sp --analysis dc --probe 'v(out)' --spec 'v(out) > 0.4' --runs 8192 --seed 29 --campaign results --auto-stop --min-yield 0.99 --alpha 0.05 --json
```

Both probabilities are fractions strictly between zero and one. The trial
cap is `--runs`. Looks double from 64 and include the exact cap. Each point
gets an equal share of alpha. At fraction t of the cap, cumulative spending
is twice the upper normal tail at the two-sided critical value divided by
the square root of t (Lan–DeMets O'Brien–Fleming spending). Each increment
funds a two-sided Clopper–Pearson interval. Unresolved draws count against
the lower bound and in favor of the upper bound.

`summary.auto_stop.points` gives each point's decision look `n`, incremental
`alpha`, counts, `ci_lo`, `ci_hi` and `verdict`. A point keeps its decision
while the other points continue. The regular report uses the common final
sample count. A yield below target exits 1. An undecided result at the cap
exits 5. The confidence guarantee covers joint yield only. Descriptive mean,
sigma and Cpk are marked `after_stopping`. Resume checks the rule, target,
alpha, specs, point count and cap.

## Study trim plan

`zams study trim PLAN.json --json` selects the code whose measured value
is closest to the target at each corner. Supply a regular JSON file up to
16 MiB. This plan sets a 5 mV tolerance on a 1.2 V reference.

```json
{
  "deck": "bandgap.sp", "analysis": "op", "probe": "v(vref)",
  "code_param": "trim_code", "code_min": 0, "code_max": 31, "code_step": 1,
  "target": 1.2, "tol": 0.005, "search": "binary",
  "corners": [
    {"name": "tt", "temp_c": 27, "params": {"rscale": 1}},
    {"name": "hot", "temp_c": 85, "params": {"rscale": 1.2}}
  ]
}
```

- Resolve `deck` relative to the plan. Each code must produce one deck point.
  Use `op` for the operating point or `dc` for the start of the DC sweep.
- Set the SPICE parameter `code_param` to integers starting at `code_min`,
  advancing by `code_step` (default 1) while the code is at most `code_max`.
  The step must be positive. Use 1 to 4096 codes with bounds within ±2^53.
- Omit `corners` for one nominal run. Otherwise supply 1 to 512 objects
  with unique names. Each may set `temp_c` and numeric `params` overrides.
  Leave `code_param` out of these overrides.
- The default `binary` search requires a strictly increasing or decreasing
  response. It checks monotonicity only at sampled codes. Use `exhaustive`
  for arbitrary responses. Ties favor the lower code.

`summary.corners[]` gives `name`, `best_code`, `measured`, signed `error`
(`measured - target`), `within_tol`, `saturated` and the number of evaluations
(`evals`). A corner saturates when it misses the nonnegative absolute
tolerance `tol` at either end of the reachable grid. `summary.trim_summary`
counts total, passed, failed and saturated corners and gives `worst_abs_error`.

Only the selected code at each corner runs the deck's `.assert` and
`.biaschk` checks, using the original transient sources. The check's
`point` is the zero-based corner index. A violated assertion or missed
tolerance exits 1. Invalid input exits 3. A solve failure at the operating
point or during the assertion transient exits 4.

## PVT waveform equivalence

Use `zams study equiv --pvt MANIFEST.json --epsilon-v 1m --delta-t 10p --glitch-min-width 20p --glitch-min-amp 5m --json`
to compare one pair of recordings per process, voltage and temperature
corner. The manifest supplies both paths, so omit `--a` and `--b`.

```json
{
  "corners": [
    {"name": "typ", "a": "ref/tt.zwf", "b": "dut/tt.zwf",
     "process": "tt", "voltage_v": 1.0, "temp_c": 27},
    {"name": "slow", "a": "ref/ss.zwf", "b": "dut/ss.zwf"}
  ]
}
```

Use a regular JSON file up to 16 MiB with 1 to 4096 corners. Each needs a
unique `name` and paths `a` and `b`, absolute or relative to the manifest.
`process`, `voltage_v` and `temp_c` are optional labels. Names and process
labels must be nonblank strings of at most 256 bytes. Voltage and temperature
must be finite numbers. Each recording must have one run with at least
two samples, a strictly increasing `time_s` axis and one voltage signal.
Bare node names denote voltages. Current probes such as `i(v1)` are invalid.

Supply all four limits in volts and seconds. Use nonnegative values and
choose `--delta-t` strictly between zero and 10% of the shorter trace span.
The default comparison requires equal trace spans and matches qualifying
glitches in order. It shifts the whole recording by the difference in start
times, which must be within `--delta-t`. If both recordings start together,
the shift is zero. Identical time axes require every pair of samples to
agree within `--epsilon-v`. For different axes, the comparison checks both
sets of sample times with interpolation after the shift. A 20 ps delay
inside a ramp of 0.1 V/ns therefore needs 2 mV of voltage tolerance when
both recordings start together, even with `--delta-t 100p`.

Use `--rnm-side a` or `--rnm-side b` for a held signal.
An analog transition can share a matching held edge only if it spans a
single sample interval no longer than `--delta-t`. Longer ramps remain
linear even when the recordings have identical sample times and values.
Alternatively, `--autonomous metrics-only` compares period and RMS jitter
within `--delta-t` and the first three harmonic RMS voltages within
`--epsilon-v`. It needs at least three rising mid-swing crossings.

Read `summary.study_equiv.corners[]` in manifest order for the labels,
`reason_code`, `mode` and `time_axes_identical`. In `tube` mode, `n_a` and
`n_b` count events and `a_to_b` and `b_to_a` report directional coverage.
Both can be true even when the required alignment fails.

An excursion of at least `--epsilon-v` counts as an event. When the counts
differ on aligned traces, a smaller swing can confirm the same event if it
moves in the same direction and the two swings agree within `--epsilon-v`.
A flat segment cannot confirm a missing event. Glitches are checked
separately and must meet both `--glitch-min-amp` and `--glitch-min-width`,
even inside the voltage tolerance.

An overshoot above a clock high or an undershoot below a clock low can
count as a separate glitch. The samples on each side of the peak must
settle within a voltage range of 1% of `--glitch-min-amp` for at least
`--glitch-min-width`. When the minimum width is zero, the required
settling time is `--delta-t`. A slow ramp can meet both limits. To count
as settled, the section's net slope must be at most 10% as steep as
each adjoining mean slope, from the near end to the peak and from the
far end to the base. The comparison measures the excursion from these
levels and checks the width of analog pulses at half prominence.

| Reason code | Meaning |
| --- | --- |
| `PASS` | All applicable checks passed. |
| `UNMATCHED_GLITCH` | Qualifying glitches differ in count, polarity or timing beyond `--delta-t`. |
| `EVENT_COUNT_MISMATCH` | The traces have different event counts. |
| `TUBE_EXCEEDED` | A same-axis sample exceeds the voltage limit, directional coverage fails, or a metrics-only limit is exceeded. |
| `ORDER_VIOLATED` | Different axes have coverage both ways but fail the equal-span, start-time or aligned voltage check. |
| `TUBE_USAGE_INVALID` | The recordings or limits are invalid for the selected mode. |

`summary.study_equiv.pvt_summary` gives `total`, `passed`, `failed`,
`inconclusive` and `worst_corner`. All passes exit 0 with a null worst
corner. A mismatch exits 1. Invalid input exits 3 (`TUBE_USAGE_INVALID`).
An unreadable recording counts as inconclusive and later corners still run.
`worst_corner` names the first corner with the highest nonzero exit code.

## 6T SRAM stability and yield

Run `zams study sram PLAN.json --json` with one or more modes. Deck paths
are relative to the plan. Each deck supplies its own wordline, bitline and
supply biases. The plan sets the sweep range and sample count.

```json
{
  "vdd": 1.0, "sweep_points": 41, "seed": 1, "runs": 16, "variation": "mismatch",
  "hold": {"deck": "hold.sp", "sweep_source": "Vqb", "probe_q": "v(q)", "probe_qb": "v(qb)", "min_snm_v": 0.15},
  "read": {"deck": "read.sp", "sweep_source": "Vqb", "probe_q": "v(q)", "probe_qb": "v(qb)", "min_snm_v": 0.10},
  "write": {"deck": "write.sp", "sweep_source": "Vbl", "probe_q": "v(q)", "probe_qb": "v(qb)", "min_margin_v": 0.10}
}
```

For hold and read, sweep the inverter input from zero to `vdd`. If QB is
the clamped input, Zams mirrors the Q transfer curve. To measure mismatch
between inverters, break the feedback loop and drive both inverter inputs
from the same source. Probe the two outputs separately. Zams takes the
smaller square side from the two lobes of the piecewise-linear butterfly.
A cell without two stable states has zero margin.

For write, sweep the bitline on the Q side down from `vdd`. The deck must
start with Q high, so add `.nodeset v(q)=VDD v(qb)=0` with the numeric
supply voltage. Without it, DC can settle on the metastable state. A trial
is unresolved unless Q minus QB exceeds half of `vdd` at the first point.
The margin is the interpolated bitline voltage where Q first falls below
QB, or zero without a flip.

Use 5–1001 points (default 51) and 1–4096 trials (default 1). The seed
defaults to 1 and omitted limits to zero. Variation defaults to `none`
for one run and `mismatch` otherwise. SPICE random expressions count as
mismatch. Use `process` for Spectre process statistics or `both` for all
draws. `process` exits 3 if a deck has no `statistics` block. Modes use the same seed and trial index.

With `variation` set to `none`, deck assertions bind to the nominal run.
In Monte Carlo, each sampled deck runs its own assertions. A failed or
unresolved assertion makes that trial unresolved and keeps it in the yield
denominator.

Read `summary.sram_yield` for `hold_snm_v`, `read_snm_v`, `write_margin_v`
and `joint_yield`. Each enabled metric reports population sigma and
one-sided Cpk on resolved values. Cpk is null at zero sigma or if any trial
is unresolved. Unresolved trials and zero margins count as failures even at
a zero limit. Joint yield counts trials
that meet every enabled minimum divided by all requested trials. Any
failure exits 1.

## Study spec matrix

`study run` and `study report` with `--json` add a `spec_matrix` table in
`runs` and publish all rows in `spec_matrix.csv`. Later runs and reports
refresh an existing matrix even without `--json`. The stored `report.json`
retains its existing format. Each point and spec has a row with limits,
counts, yield, marginal 95% exact bounds, mean, population sigma, Cpk,
worst margin and verdict. Coverage is the resolved fraction. SOA is
`not_checked`. Layout is `schematic` or the SHA-256 of the extraction
selected by the test's `analysis.parasitics` path relative to the manifest.

## Study fault plan

`zams study faults plan.json --json` injects one fault at a time into a deck.

```json
{
  "deck": "monitor.sp",
  "analysis": "op",
  "probe": "v(out)",
  "detect_probe": "v(flag)",
  "detect_threshold": 0.5,
  "detect_polarity": "high",
  "min_coverage": 0.9,
  "r_short_ohm": 0.001,
  "faults": [
    {"name": "short", "kind": "short_to_gnd", "node": "out"},
    {"name": "bridge", "kind": "bridge", "node_a": "in", "node_b": "out"},
    {"name": "drift", "kind": "param", "param": "r1_val", "value": 1200}
  ]
}
```

- `deck` is relative to the plan and must have one deck point.
- `analysis` is `op` or `dc`. DC requires a `.dc` card with one axis and
  samples its last point.
- Use either a positive `detect_delta`, the absolute change in `probe` from
  golden, or all three threshold fields. Polarity `high` detects at or above
  the threshold and `low` at or below it.
- The golden (fault-free) circuit must not satisfy the detection rule.
  Otherwise the plan exits 3 without a coverage result.
  Only the golden circuit runs `.assert` and `.biaschk`. A violation exits 1.
- `faults` holds 1 to 2048 uniquely named entries. Nodes and probes must be
  in the top-level scope, using letters, digits and underscores. Paths into
  subcircuits such as `x1.out` are rejected.
- `r_short_ohm` sets shorts and bridges (default 0.001). `r_open_ohm` is
  validated but unused. Unknown fields are errors.

`summary.faults` lists each `name`, `status` (`detected`, `undetected` or
`solve_error`), `value` and `detect_value`. `summary.fault_summary` gives the
counts, `coverage`, `min_coverage` and `golden_value`. Solve errors count as
missed. Coverage below the optional `min_coverage` (0 to 1) exits 1. Invalid
plans exit 3 and a failed golden solve exits 4.

## Frozen-state AC snapshots

```sh
zams sim --netlist bias.sp --probe 'v(out),i(Vdd)' --actimes 10u,30u --json
```

Supply a `.tran` and an `.ac` sweep in the deck, and select voltage
(`v(node)` or `v(node,ref)`) or branch current (`i(branch)`) probes.
Give 1 to 64 strictly increasing SPICE times from zero through `tstop`,
inclusive. The transient lands on each requested time. For each settled
state Zams linearizes the circuit there and runs the deck's AC sweep.
Use `--uic` to skip DC initialization. Other supported simulation options
are `--threads`, `--set`, `--param-seed`, `--temp`, `--osdi` and `--osdi-dir`.

Text output gives a `# actimes` line per time and a table per settled state.
With `--json`, read `summary.actimes.reason_code`, `t_stop_s` and `snapshots[]`.
Each snapshot contains `time_s`, `reason_code` and two result fields.

- `settlement` reports voltage and current changes `dv` (V) and `di` (A),
  the DC residual `equilibrium_distance` and the growth estimate `g2_growth`.
  Nonfinite numbers appear as `null`.
- `ac` contains `columns` and numeric `rows`. Each row starts with
  `frequency` in Hz, then `mag(PROBE)` and `phase_deg(PROBE)` per probe.
  An unsettled snapshot has `"ac": null`. Settled snapshots retain their tables.

Settlement requires finite values with `dv` at most 1 nV, `di` at most
1 pA, `equilibrium_distance` at most 1e-6 and `g2_growth` at most 0.5.
Both change limits include drift projected over the print interval.
After two trapezoidal steps, the current check discounts an alternating
branch current only when both successive endpoint averages agree with the
recomputed DC current within projected roundoff. For an alternating private
`ddt()` rate, both successive averages must agree with zero within
differencing roundoff. Even the largest endpoint rate projected over one
print interval must stay within the voltage change limit.
The growth estimate ignores roundoff separately for voltage and current.
Zams reports `di` as zero at or below the current roundoff floor of
`64 × ε × max(I_peak, I_KCL)`. Here `ε` is double-precision machine epsilon
and `I_peak` is the largest absolute branch current at the snapshot.
`I_KCL` is the largest sum of absolute current terms at a branch terminal,
including charge terms divided by the last step size (the print interval
at time zero).

Malformed lists, unsupported options and `-o FILE.csv` exit 2. Invalid
ordering or range exits 3 (`ACTIMES_INVALID_RANGE`). Any unsettled
snapshot gives `ACTIMES_UNSETTLED` and exit 5. A settlement result of
`PASS` describes the snapshots only. Inspect the top-level `checks` and
`exit_code` for binding deck assertions, which exit 1 on violation.

## Frozen-state loop stability

This three-pole loop settles after a change in reference current. Check
the loop at two times after the ramp.

```sh
cat > loop.sp <<'SPICE'
Buffered three-pole regulator
Iref 0 p PWL(0 0 1u 0 2u 1m)
Vprobe p n 0
Rp p 0 1k
Rn n 0 1k
Gx 0 x n 0 1m
Rx x 0 1k
Cx x 0 1n
Gy 0 y x 0 1m
Ry y 0 1k
Cy y 0 1n
Gz 0 z y 0 1m
Rz z 0 1k
Cz z 0 1n
Greturn p 0 z 0 8m
.tran 100n 300u
.stb Vprobe dec 17 100 10meg
.end
SPICE
zams sim --netlist loop.sp --stbtimes 250u,300u --threads 4 --json
```

Expect a gain margin of about 6.02 dB and zero right-half-plane poles
at both times. For your own deck, include `.tran` and a single-probe
`.stb` sweep. Insert a zero-volt source in series with the loop. Use
`--probe NAME` to override the source named on the `.stb` card.
The [AC snapshot time limits and settlement checks](#frozen-state-ac-snapshots)
apply. Run `--actimes` and `--stbtimes` separately.

Read `summary.stbtimes.snapshots[]` for each requested time. A settled
snapshot can report Tian loop gain, gain and phase margins, and the number
of closed-loop right-half-plane poles (`stb.rhp_poles`). A growing mode
can fail the check even with a positive phase margin at the probe.
Instability exits 1. An unsettled state has `"stb": null` and leaves later
snapshots available. Unsettled states and unresolved stability give
exit 5. Check `status` and `reason_code` at each time.

## RFIC study plans

Run the [native two-port example](../crates/zams-cli/tests/rfic/native.json)
from the repository root without a PDK.

```sh
zams study rfic crates/zams-cli/tests/rfic/native.json --threads 4 --json
```

A `zams.rfic/1` plan lists named `tests` and optional `corners`. Each
corner can specify an `include`, `temp_c` and parameter overrides in `set`.
Paths are relative to the plan file. For the [SG13G2 HBT example](../crates/zams-cli/tests/rfic/sg13g2.json),
place the trusted model bundle at `bundle/` beside the plan. Use
`zams study rfic --help` for the available metrics and load conventions.

| Test kind | Inputs | Measurements |
| --- | --- | --- |
| `lna` | `frequencies_hz` | Matched gain, noise figure and small-signal stability |
| `linearity` | `f1_hz`, plus `p1db` or `f2_hz` or both | Compression and third-order intercepts |
| `pa` | `f1_hz`, `pin_dbm`, `supply` and optional `loads_ohm` or `gamma` | Output power, supply efficiency and power-added efficiency |

Use inclusive `min_` and `max_` limits such as `"min_gain_db": 7`. Zams
checks every row at every corner, even beyond the 20-row JSON preview.
Use `-o FILE.json` for full tables. A failed limit exits 1. Unresolved
measurements, including a sweep that misses the 1 dB crossing, exit 5.

## Small-signal summaries

`ac --xf --psrr VDD,VP,VN` and `ac --xf --cmrr VP,VN` combine unit gains
from the same sweep. In JSON, `summary.psrr` or `summary.cmrr` lists each
point's `dc_db`, `worst_db`, `worst_hz` and first `unity_hz`. Rejection is
20 log10 of the magnitude of differential gain divided by leakage. A zero
leakage or missing crossing yields null. Include 0 Hz for a DC value.

`ac --pz` lists `summary.doublets[].pairs` for transfer analyses. One-based
indices refer to the displayed roots. Pairing is greedy by distance divided
by the larger root magnitude, then pole and zero index. The default
`--doublet-tol` is 0.2. Exact matches are `cancelled`. Each pair includes
`tau_s` and the magnitude of the simple-pole step residue relative to DC
gain. Complex poles also have `omega_n_rad_s` and `q`. Undefined values are
null.
