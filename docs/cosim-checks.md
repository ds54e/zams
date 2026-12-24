# Co-simulation checks and recordings

Add `timing_checks` to a [connection map](cosim.md). Both map versions
accept the same check fields.

```json
{"timing_checks":[{"name":"capture","data":"d","clock":"clk","setup_ps":2,"hold_ps":0.5}]}
```

Select `rising`, `falling` or `both` with `clock_edge` and `data_edge`.
The defaults are rising clock edges and both data edges. Each supplied
limit checks the shortest gap in physical time and on the delivered wire.
A wire-only pin has no physical check. Omitted limits yield metrics relative
to zero without a verdict. Equality passes. Negative slack fails with exit 1.
No qualifying edge pair gives exit 5. Add `"report_only":true` to an entry to
keep the same verdict with `binding:false`. Map edits invalidate checkpoints.

Use `cosim --json` for [structured results](contract-v1.md). Timing margins
are seconds. The time of the worst pair is unavailable. Use `--min-pulse-ps`
to check complete logic pulses. No complete pulse gives exit 5. A short pulse
gives exit 1 and recording continues. Inspect `summary.pulse_violations` and
up to 20 examples alongside the minimum width in `checks`.

Repeat `-o` for a native `.xwf2` or `.zwf` recording, `.events`, `.vcd` and
`.fst`. Native files publish before conversion. A failed limit preserves
the recordings. A failed cold verification discards unverified results.
Use `--no-wave` for scalars alone. A Monte Carlo run reports map violations
separately from yield requirements.
