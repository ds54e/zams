# Co-simulation checks and recordings

Add a `checks` object to a [v3 connection map](cosim.md#pin-map).

```json
{"checks":{"setup_hold":[{"name":"capture","data":"d","clock":"clk","setup_ps":2,"hold_ps":0.5}],
           "pulse":[{"name":"width","signal":"clk","high_ps":5,"low_ps":5}],
           "non_overlap":[{"name":"phases","a":"phi1","b":"phi2","non_overlap_ps":1}]}}
```

Select `rising`, `falling` or `both` with `clock_edge` and `data_edge`.
The defaults are rising clock edges and both data edges at the DUT.
Physical setup uses the last far-threshold arrival, or the next arrival
for data in transition. Hold starts at the first near-threshold departure.
A departure counts even if data stays between thresholds through stop.
Coincident arrivals count against hold alone. A capture with steady data
passes as quiet. No capture or an unfinished hold window gives exit 5.
Non-overlap includes intervals already active at startup or still open
at stop. For an open overlap, the reported duration ends at stop.
Negative slack gives exit 1. Set `report_only` per check or under `report`
to keep verdicts without binding the exit status.

Set `structure.timing_max_step_ps` to cap the analog step. With
`--verify-timing`, a second run limits each island to half its largest
accepted step, even when adaptive stepping stayed below the cap. A margin within
`uncertainty_s` is inconclusive. Inspect `summary.timing` in JSON for up
to five worst rows per domain, ordered by slack, clock time and kind,
and runt peaks and durations. Times are seconds.

Put `"rtl":[{"name":"state","path":"u_ctl.state"}]` under `observe`.
Use `--observe-out trace.observe` to record changes without waking the
bridge. RTL observation uses SV synchronization and requires ticks of
10 fs or longer. Verilator logic observations are two-state. The sidecar begins with
`#zams.observe/1` and contains tab-separated integer femtoseconds,
name and value. Real values use `r` followed by the 16 hexadecimal digits
of their IEEE 754 binary64 representation. Event queries display observed
reals as round-trippable decimal values. The last change at each time and
index wins. A frame exceeding 65,536 raw samples adds an inconclusive check after publication.
A binding failure still wins.

```sh
zams wave query --events cosim.events --observe trace.observe --signal 'sta*' --edge rising --json -o edges.csv
```

The JSON preview contains up to 20 rows. CSV contains all matches.
An empty selection succeeds. Unknown literal names and malformed logs
give exit 3, invalid options give exit 2 and output failures give exit 6.

Use `--min-pulse-ps`
to check complete logic pulses. No complete pulse gives exit 5. A short pulse
gives exit 1 and recording continues. Inspect `summary.pulse_violations` and
up to 20 examples alongside the minimum width in `checks`.

Repeat `-o` for a native `.xwf2` or `.zwf` recording, `.events`, `.vcd` and
`.fst`. Native files publish before conversion. A failed limit preserves
the recordings. A failed cold verification discards unverified results.
Use `--no-wave` for scalars alone. A Monte Carlo run reports map violations
separately from yield requirements.

## Map migration

Use these sections to migrate a flat map. Rename `timing_checks` to `setup_hold` and move the ADC strobe and code out of the spectrum report. Put remaining electrical defaults under `structure.settings`.

<!-- map sections -->
| Section | Fields |
| --- | --- |
| `structure.ports` | `a2d`, `d2a`, `io`, `inout`, `acmi`, `a2d_real`, `d2a_real`, `io_real`, `io_udn` |
| `structure` | `auto_connect`, `instance`, `portable_udn`, `sample_ps`, `timing_max_step_ps`, `islands`, `connectmodules`, `vams`, `power_rails`, `domains`, `rules` |
| `structure.captures` | `adc` |
| `observe` | `rtl`, `probes` |
| `checks` | `setup_hold`, `pulse`, `non_overlap` |
| `report` | `worst`, `report_only`, `jitter`, `adc_spectrum` |
<!-- end sections -->

The solver identity `structure_sha256` includes the canonical structure and referenced file digests. The recording layout has a separate `observe_sha256`. Changing a check limit or report does not change the trajectory identity.
