# Co-simulation checks and recordings

Add a `checks` object to a [v3 connection map](cosim.md#pin-map).

```json
{"checks":{"setup_hold":[{"name":"capture","data":"d","clock":"clk","setup_ps":2,"hold_ps":0.5}],
           "pulse":[{"name":"width","signal":"clk","high_ps":5,"low_ps":5}],
           "non_overlap":[{"name":"phases","a":"phi1","b":"phi2","non_overlap_ps":1}]}}
```

Select `rising`, `falling` or `both` with `clock_edge` and `data_edge`.
The defaults are rising clock edges and both data edges at the DUT.
Physical setup uses the last far-threshold arrival. If data is between
thresholds at capture, setup waits for the next valid level. This includes
data that starts between thresholds and a runt that returns to the same
level. Hold starts at the first near-threshold departure.
A departure counts even if data stays between thresholds through stop.
Coincident arrivals count against hold alone. A capture with steady data
passes as quiet. No capture, data still awaiting a valid level at stop,
or an unfinished hold window gives exit 5.
Non-overlap includes intervals already active at startup or still open
at stop. For an open overlap, the reported duration ends at stop.
Negative slack gives exit 1. Set `report_only` per check or under `report`
to keep verdicts without binding the exit status.

Set `structure.timing_max_step_ps` to cap the analog step. With
`--verify-timing`, a second run halves each island's initial step and limits
its maximum step to half the largest accepted step. It also tightens the
ramp and local error controls so that edges get finer steps even when the
longest step was in a quiet interval.

The reported slack comes from the original run. Its estimated
`uncertainty_s` is four times the absolute change in slack plus an allowance
for timestamp roundoff. A slack within that distance of zero is inconclusive
(exit 5). With `--sweep --verify-timing`, each corner
gets its own second run. The table adds `timing_*_uncertainty_s` columns
for configured limits and keeps the original run's slack and hashes.
JSON checks identify the corner by `point`. For a single run, inspect
`summary.timing` in JSON for up to five worst rows per domain,
ordered by slack, clock time and kind,
and runt peaks and durations. Times are seconds.

Use `--observe clk,state=u_ctl.state` to record DUT signals without waking
the bridge. Paths are relative to the DUT and case-sensitive. Repeat the
flag or separate selections with commas. The path is the default label.
Choose unique paths and labels. The log defaults to `cosim.observe` and
`--observe-out trace.observe` selects another file. With `--no-wave` only
the observation hash is reported.

On Unix, Icarus and Xezim use VPI by default with `--observe` and support
1 fs ticks. The shim confirms startup and resolves the selected signals
before the first exchange. It snapshots every signal at startup and samples
settled values once per active time slot, including changes between exchanges.
Only the final value at each time matters. Zero-duration glitches and
callback order are invisible. If an active-edge `$finish` cancels a pending
read-only sample, the run reports an incomplete observation and omits that
sample. Delay `$finish` past the edge to allow nonblocking assignments to settle.

You can also put `"rtl":[{"name":"state","path":"u_ctl.state"}]` under
`observe` in the map. With `--observe`, the combined selection is sorted
by path. Map-only SV harness observation retains map order and requires
`--sync sv` with ticks of 10 fs or longer. Verilator uses its two-state DPI
harness. Logic signals can be 1 to 1024 bits wide. Unpacked arrays are
unsupported. The sidecar begins with
`#zams.observe/1` and contains tab-separated integer femtoseconds,
name and value. Real values use `r` followed by the 16 hexadecimal digits
of their IEEE 754 binary64 representation. Event queries display observed
reals as round-trippable decimal values. The last change at each time and
index wins. A frame exceeding 65,536 raw samples adds an inconclusive check after publication.
A binding failure still wins.

```sh
zams wave query --events cosim.events --observe trace.observe --signal 'sta*' --edge rising --json -o edges.csv
```

For scalar logic in either log, `--edge rising` matches `0` to `1`, `0` to
`x` or `z`, and `x` or `z` to `1`. Falling edges reverse these transitions.
A pulse through an unknown level can therefore produce two matches per edge.
Only `--edge any` includes initial values and changes between `x` and `z`.
Vectors compare as unsigned values when both values are fully known.
Real signals compare numerically.

The JSON preview contains up to 20 rows. CSV contains all matches.
An empty selection succeeds. Unknown literal names and malformed logs
give exit 3, invalid options give exit 2 and output failures give exit 6.

Use `--min-pulse-ps` to check complete logic pulses during cosimulation or
event export. This option accepts plain picoseconds or short SPICE durations.
Use `--save-state FILE --save-at 50ps` to record a checkpoint. Include a time
unit with `--save-at` for both `sim` and `cosim`.

An `a2d` edge completes when the receiver reaches the opposite
known level. For example, `0 → X → 1 → X → 0` measures from the 1 to the final
0. Returning through X to the same level adds no edge. Z interrupts the pulse.
No complete pulse gives exit 5. A short pulse gives exit 1 and recording
continues. Inspect `summary.pulse_violations` and up to 20 examples alongside
the minimum width in `checks`.

Repeat `-o` for a native `.zwf` recording, `.events`, `.vcd` and
`.fst`. Native files publish before conversion. Recordings survive failed limits.
A failed cold verification discards unverified results.
Use `--no-wave` for scalars alone. A Monte Carlo run reports map violations
separately from yield requirements. A quiet timing check leaves its slack
column empty and the trial can still pass. An explicit numeric yield
requirement on that column needs a measured value to pass.

In `mc --analysis cosim`, a binding map failure marks the row `failed` and
gives exit 1. An inconclusive binding check marks it `unresolved` and gives
exit 5 unless a failure takes precedence. Completed trials keep their scalar
values and hashes. Yield still uses the requested specs independently.
Check stderr for the affected runs or use `--json` for per-trial checks and
the counts `summary.map_violations` and `summary.map_inconclusive`. The counts
include report-only results, which leave the verdict unchanged.

In `study run`, a failed or inconclusive
binding map check prevents that trial from passing joint yield. Each
individual spec still uses its captured measurement. See
`points[].cosim_checks` in `report.json` for affected tests, verdicts,
check names and trial counts. `study report` reads stored verdicts.
Before reusing them, `study run --resume` checks the preprocessed SV and
files read with `$readmemh`, `$readmemb` or `$fopen`. Use a literal path or
a string parameter that resolves after preprocessing. Relative runtime
paths start in the directory where you invoke Zams.

## Map migration

Use these sections to migrate a flat map. Rename `timing_checks` to `setup_hold` and move the ADC strobe and code out of the spectrum report. Put remaining electrical defaults under `structure.settings`.

<!-- map sections -->
| Section | Fields |
| --- | --- |
| `structure.ports` | `host`, `a2d`, `d2a`, `io`, `inout`, `acmi`, `a2d_real`, `d2a_real`, `io_real`, `io_udn` |
| `structure` | `auto_connect`, `instance`, `portable_udn`, `sample_ps`, `timing_max_step_ps`, `islands`, `connectmodules`, `vams`, `power_rails`, `domains`, `rules`, `snapshots` |
| `structure.captures` | `adc` |
| `observe` | `rtl`, `probes` |
| `checks` | `setup_hold`, `pulse`, `non_overlap`, `rnm_drift` |
| `report` | `worst`, `report_only`, `jitter`, `adc_spectrum` |
| `power_domains` | `rail`, `isolation`, `hysteresis_v`, `hysteresis_i`, `four_state` |
<!-- end sections -->

The solver identity `structure_sha256` includes the canonical structure and referenced file digests. The recording layout has a separate `observe_sha256`. Changing a check limit or report does not change the trajectory identity.

## MAP v4

Set `schema_version` to 4 to use `structure.snapshots` and the root array
`power_domains`. Both versions reject nested `power_domains`, including in
`structure.settings`, even when the root array is present.
All v3 fields keep their meaning. Changing only the version
does not change `structure_sha256`.

```json
{"schema_version":4,
 "structure":{"ports":{"a2d":[{"port":"a","node":"in"}]},
              "snapshots":[{"t":2e-9,"probes":["in","V(vdd,in)"]}]},
 "power_domains":[{"rail":"vdd"}]}
```

Each snapshot probe becomes a transient measurement, here `v(in)@2e-9` and
`v(vdd,in)@2e-9`. Times are seconds, strictly increasing and no later than
the transient stop. Qualify probes as `island.node` with several decks.
Column names must be unique within each deck, ignoring ASCII case, including
existing transient measurements.

A power domain names a live supply node. An unknown rail is an error, and
DUT outputs cannot drive it. To monitor `vdd`, set the deck parameters
`cosim_power_vdd__v_off`, `cosim_power_vdd__v_on` and `cosim_power_vdd__v_rec`
in volts. A positive `hysteresis_v` lowers the off threshold and raises the on
threshold by that amount. Use `cosim_power_vdd__dwell_fs` to qualify both edges.

For active isolation, list scalar crossings on the source rail. For example,
`{"port":"q","iso_en":"iso","clamp":0,"dwell_fs":1000}` in the `isolation`
array clamps `q` low after `iso` stays high for 1 ps. The same dwell applies
to release. Use `1` for high or `"latch"` to hold the last bit seen while
powered and transparent. With `four_state` set to true, other scalar d2a
outputs on that rail count as unisolated.

Whenever the rail is outside ON, a missing or inactive clamp produces X and
fails the isolation check even with `report_only`. An unknown enable or latch
value produces X and an `INCONCLUSIVE` result. CKP5 replay preserves pending
dwell times, latched bits and earlier isolation failures. See
`zams cosim --help map` for backend and timing requirements.

Invalid maps give exit 3 with one of these codes.

| Code | Cause |
| --- | --- |
| `MAP_SCHEMA_TOO_NEW` | A v3 map uses a v4 section |
| `MAP_UNKNOWN_KEY` | Unknown or misplaced v4 field, including keys inside snapshot and power domain entries |
| `MAP_INVALID` | Invalid snapshot or power domain value |
| `BACKEND_UNSUPPORTED` | Nonzero current hysteresis (`hysteresis_i`) on a voltage rail |
| `BACKEND_LACKS_4STATE_POWER` | No crossing for a four-state rail or missing four-state transport on a required port |

## Frozen AC and loop stability

Use `cosim --actimes` and `--stbtimes` together or separately to measure
the circuit at committed exchanges. This three-pole amplifier changes
feedback at 10 ns. The two sweeps capture the settled states on either
side of the change. Use Icarus, Xezim or Verilator.

```sh
cat > amp.sp <<'SPICE'
Digitally trimmed amplifier
Vdd vdd 0 1
Rbias code 0 1meg
Cpad code 0 50f
.model trim sw(ron=500 roff=1e12 vt=0.5 vh=0.1)
Sload p 0 code 0 trim
Iref 0 p dc 0 ac 1m
Vprobe p n 0
Rp p 0 1k
Rn n 0 1k
Gx 0 x n 0 1m
Rx x 0 1k
Cx x 0 1p
Gy 0 y x 0 1m
Ry y 0 1k
Cy y 0 1p
Gz 0 z y 0 1m
Rz z 0 1k
Cz z 0 1p
Greturn p 0 z 0 8m
.tran 50p 20n
.stb Vprobe dec 16 1meg 10g
.ac dec 10 1meg 10g
.end
SPICE
cat > trim.sv <<'SV'
`timescale 1ps/1fs
module dut(output reg trim);
  initial begin trim = 0; #10000 trim = 1; end
endmodule
SV
cat > trim.json <<'JSON'
{"schema_version":3,"structure":{
 "settings":{"vdd":"vdd","tr_ps":40,"rhi":50,"rlo":50},"sample_ps":100,
 "ports":{"d2a":[{"port":"trim","node":"code"}]}}}
JSON
zams cosim amp.sp trim.sv --top dut --connect trim.json --no-wave \
  --probe 'v(p)' --actimes 4n,17n --stbtimes 4n,17n --json
```

Read `summary.actimes.snapshots[]` and `summary.stbtimes.snapshots[]`.
As `d2a.trim` changes from `"0"` to `"1"`, the AC magnitude at 1 MHz falls
from 100.01 mV to 83.34 mV. The Tian gain margin rises from 6.02 dB to
12.04 dB and phase margin from 27.14° to 67.60°. Both states have zero
closed-loop right-half-plane poles. A positive margin alone cannot rule
out an unstable pole.

- Use `.ac` with a voltage `--probe` and `.stb` with one zero-volt probe.
  Keep both sweeps on the same analog island. The solver holds the digital
  drives and linearizes the circuit at the accepted analog state.
- Give each flag up to 64 strictly increasing exchange ticks from zero
  through transient stop. Sampled mode requires the sample grid or stop.
  Omit `--sweep`, `--save-at`, `--restart` and `--incremental`.
- A slewing bridge, excessive drift or failed DC settlement check gives
  `ACTIMES_UNSETTLED` and a `null` sweep. Other snapshots remain available.
  Unsettled states and unresolved stability give exit 5. Instability gives
  exit 1. Check the overall status as well as each snapshot.

## RNM voltage drift

For a real receiver named `sense`, declare
`"checks":{"rnm_drift":[{"port":"sense","max_v":0.002}]}`.
The meter evaluates the differential voltage at both ends and any interior
extremum of each sealed quadratic. It compares that voltage with the solver
publication (`internal_v`) and the word delivered at the last OPEN (`dut_v`).
The latter includes any delay until the next digital tick. A declared limit
applies to the absolute DUT peak in volts. A peak interval wholly at or below
the limit passes, an interval wholly above fails with exit 1, and an interval
straddling the limit gives exit 5. Undeclared ports report `NOT_CHECKED`.

## Checkpoint probes

Regenerate CKP4 and older images with `cosim --save-at TIME --save-state FILE`.
CKP5 records the requested tick and the first sealed exchange at or after it. Multiply
by `branch.tick_fs` for femtoseconds. The branch rollback count excludes
the prefix. Plain `--restart FILE` replays the HDL prefix from time zero
and skips the analog prefix. Keep the same HDL project, digital backend
and resolved input bindings. Even a suffix-only HDL edit requires a new
checkpoint. The synchronization transport can change.

Add `--held-drive` to restore to stop digital execution at the cut.
The analog solver continues to transient stop with the existing logic
and RNM drive targets. Crossings still appear in the event log.
With `--observe-out`, the RTL log ends at the cut and includes changes
at that tick.

## Branch timelines

Declare each host input in the parent map before saving the CKP5 image.
For example, add `"host":[{"port":"sel","width":2,"init":"00"}]` under
`structure.ports`. Host inputs have no analog node. The DUT can use them
to control its outputs. They follow all analog receivers in the sense bus.

Use `cosim --branch-stim FILE` with the original inputs and options.
For a 1 ps clock and a cut at tick 20, a timeline can contain

```text
#zams.dtl/1 tick_fs=1000
21 sel 01
48 sel 10
```

The header must match the wire clock. Each subsequent line gives a decimal
tick, a host port name and an exact-width MSB-first word of 0, 1, x or z.
Two-state peers accept only 0 and 1. Sort strictly by tick then port name.
Ticks must be after the actual cut (zero for a cold run), through stop
inclusive, and on the sample grid in sampled mode. Repeating a held value
still schedules an exchange and contributes zero to `effective_edges`.
A header alone requests no changes. Combining a timeline with `--save-at`,
`--sweep`, `--incremental` or `--held-drive` gives exit 2. A timeline
with `--restart` also requires the saved peer digest, including HDL and
literal ROM inputs, to match.

Use `zams study branches study.json --out results --threads 4 --json` to
run several timelines from one image. Resolve input files relative to the
manifest. Use the same cosim options as the parent, with string values.

```json
{
  "schema": "zams.branches/1",
  "checkpoint": "parent.ckp",
  "cosim": {"--netlist":"dut.sp","--sv":"dut.sv","--top":"dut","--connect":"map.json"},
  "branches": [{"name":"baseline","stim":"empty.dtl"},{"name":"alternate","stim":"change.dtl"}]
}
```

Each name selects a new working directory under the output directory.
Zams copies relative `$readmemh`, `$readmemb` and `$fopen` inputs from the
manifest directory into each worker directory. Use literal paths and
literal open modes. Read and append-update modes require an existing file.
Use distinct names made of ASCII letters, digits, dots, underscores or
hyphens, with no leading dot. Use literal relative HDL output paths
within that directory. Each worker writes `result.json`, `stderr.log`
and its own recordings. Rows follow manifest order even if a peer dies.
For a multi-island parent, include its original `--threads` value in the
manifest cosim options because CKP5 stores the per-island worker count.
Save with one thread for maximum fan-out. Every branch prepares a peer
and replays HDL from zero, so the time saved depends on the cost of the
analog prefix.
