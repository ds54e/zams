# Incremental AMS with `zams check` and `zams cosim`

In **v0.15.0**, `zams cosim --incremental` reuses a coupled prefix
checkpoint on repeated runs of the same design. Use `zams check --incremental`
for an analog transient when you want to edit a stimulus after the prefix.
Both commands bind the cache to the simulator build.

MX disk checkpoints preserve the accepted native limiter values, the bypass
bank and the adaptive controller's last interval, dominant error row and
predicted crossing. The [MX restore tests](../crates/zams-solve/tests/v015_mx_limiter_restore.rs)
verify `0 ULP` agreement with an uninterrupted run at every accepted step
after restore.
Older images without the `MXCTRL01` section still load with empty ladder
and crossing history. Regenerate them for exact continuation with ladder
hysteresis or proactive damping.

## Reuse a coupled boundary

Run the same command twice with a compatible digital backend installed.

```sh
zams cosim deck.sp dut.sv --top dut --connect map.json \
  --incremental --incremental-dir ./cache --verify-cold
```

The default cache directory is `.zams/cosim`. The first run saves one
checkpoint at the first sealed exchange at or after half the stop time.
Use `--prefix-time SEC` to choose another target on the tick grid, strictly
inside the transient. Zams preserves the normal exchange schedule, so a
quiet circuit may reach its final exchange before saving.

The key covers the build, solver settings, deck files, SV sources,
literal includes, connection map and recording grid. Even a late source edit causes
a miss. On a hit the digital peer starts from zero, receives the saved
replies and must reproduce the recorded frames through the cut. Zams
restores the analog bridge, host latches, measurements and recording
prefixes, checks the pending ACK and solves the remaining intervals.
A damaged image or divergent replay starts a fresh run and replaces the
entry on success. The cache holds one file per key. Remove unused entries
when space is limited.

Standard error reports `cache_hit`, `checkpoints_saved` and
`verify_cold_0_ulp`. The `exchanges_replay` counter shows how many exchanges
used the journal. On hits and misses, `--verify-cold` runs a second independent
trial and compares trajectory and event hashes, complete XWF2 and event
files, and scalar bits before publishing results. A mismatch exits nonzero.
With `--no-wave`, recordings stay private. Automatic reuse is incompatible
with `--sweep`, `--save-at` and `--restore`.

## Reuse an analog prefix with `zams check`

Use `--incremental` when a transient has an expensive start and you expect
to change a later stimulus. Pick a prefix time just before the earliest
change. On a miss, Zams runs from zero, saves the state at that time, and
finishes the transient. On a hit, it restores the state and output through
the prefix and solves the remainder with the edited sources.

## Try a late edit

In an empty working directory, run this 100 ns example with a 90 ns prefix.

```sh
cat > tail.sp <<'EOF'
* Late drive change on an RC load
Vin in 0 PWL(0 0 1n 1 92n 1 93n 0.5)
R1 in out 1k
C1 out 0 1p
.tran 100p 100n
.end
EOF

zams check --netlist tail.sp --probe 'v(in),v(out)' \
  --incremental --cache-dir ./cache --prefix-time 9e-8 --verify-cold \
  --determinism-threads 1,4 --json
```

In `tail.sp`, change `93n 0.5` to `93n 0.25` and repeat **only the
`zams check` command**. The input stays at 1 V until 92 ns. The new ramp
changes the output, so the second `csv_sha256` should differ from the first.
Both runs should report `PASS`.

| Change before running the command | Expected `cache_hit` | Reason |
| --- | --- | --- |
| First run with empty cache | `false` | Saves a checkpoint for each worker count |
| Change the final level at 93 ns | `true` | The ramp begins after the prefix |
| Move the ramp start from `92n 1` to `89n 1` | `false` | The input already differs at 90 ns |
| Change R1 from `1k` to `2k` | `false` | The circuit parameters changed |

The same flags work with a transient `--manifest FILE` in place of `--netlist FILE`.
Set probes per case in a manifest. `--incremental` requires a writable
`--cache-dir DIR`. Supply `--prefix-time SEC` in seconds, strictly between
zero and the stop time of every affected transient. The command line
overrides the case's numeric `prefix_time`, which overrides the manifest's
top-level `prefix_time`. The default is half the stop time.

## Read the verification results

Look in `cases[]` in the JSON report.

- `cache_hit` is true only if **every** sweep point and requested worker
  count resumed. A miss can still pass verification.
- `--verify-cold` independently runs the current deck from zero for each
  worker count, even on a miss. Both runs stop explicitly at the same
  prefix, since an extra stop can change the adaptive mesh.
  `verify_cold_0_ulp: true` means the SHA-256 hashes of the complete
  waveform CSVs match, including prefix rows, time stamps and all selected
  probes. This 0 ULP check has no tolerance. `--max-abs-v` applies only to
  a separate golden CSV comparison.
- `--determinism-threads 1,4` checks the waveform hashes across worker
  counts. Expect `determinism_0_ulp: true`. A mismatch in either hash check
  produces `FAIL` and a nonzero exit. Unrequested checks are `null`.
- On a hit, `speedup_vs_cold` is cold simulation time divided by incremental
  simulation time. With `--verify-cold` both times are measured. Without
  it, Zams estimates the cold baseline using the saved prefix solve time.
  A measured speedup of 10 or more means the incremental simulation took
  at most 10% of cold time. `wall_s` covers the entire case, including any
  verification run. Small decks can spend much of their time on setup and I/O.

## When a prefix is safe to reuse

[`PrefixCacheKey`](../crates/zams-solve/src/incremental_cache.rs) is a
SHA-256 fingerprint computed from the destination simulator and its inputs.
Reuse fails closed. The same file name or output voltage at the cut cannot
establish a match.

- The build identity comes from `ZAMS_BUILD_SHA` at compile time or, if
  unset, the SHA-256 digest of the running executable.
- The key also binds the prefix time, solver versions, effective solver settings
  (including worker count, preset, step limits and tolerances), initialization,
  temperatures, circuit topology, device parameters and model identities,
  including OSDI SHA-256 receipts.
- Source history includes changes **at** the cut. A PWL endpoint after the
  cut still matters if it sets the slope of a ramp already in progress.
  A later change can also invalidate the key if it changes a step limit.
  Library callers must supply external digital events in execution order
  through `PrefixInputs`, preserving ties, targets and values. Events at or
  before the cut enter the key.
- [`zams check`](../crates/zams-cli/src/check.rs) also binds output settings,
  including the transient grid, probes, sweep coordinates and measurements.
  Keep these fixed to reuse prefix rows.

`zams check` keeps up to 128 checkpoints with least-recently-used eviction.
A hit needs both the analog checkpoint (`.zprefix`) and the saved output
and measurement state (`.zcheck`). Missing files or failed file checksums
cause a miss. If the two restored trajectory digests disagree, the check
stops as `INCONCLUSIVE` and exits nonzero. Use a fresh cache directory to
rebuild from zero.

## Reproduce the small-circuit solver benchmark

This test counts accepted steps on a small circuit. The production target
of B01 warm wall time ≤ 10% of cold time at `0 ULP` remains open.

From the repository root, run the
[conversion test](../crates/zams-solve/tests/v013_incremental_bench.rs)
and the [100-mutation cache test](../crates/zams-solve/tests/v013_incremental_cache.rs)
for context on the [roadmap](roadmap.md).

```sh
cargo test --offline --locked -p zams-solve --test v013_incremental_bench -- --nocapture
cargo test --offline --locked -p zams-solve --test v013_incremental_cache zero_stale_hits_for_one_hundred_distinct_mutations
```

The conversion test drives two CMOS stages, a switched sampling capacitor
and RC loads using adaptive SpiceTrap. It restores at 90% of the transient
and changes the final decision at 92%. The solver compares the cumulative
trajectory digest and step count, then checks the final time, state, charge
and charge derivatives bit for bit. These checks cover warm versus cold
at 1T and 4T and agreement across worker counts.

Subtracting the restored step count from the warm total gives the number
of new accepted steps. The test requires a positive count no greater than
12% of the fresh edited run's accepted steps. The target is at most 10%
for both steps and elapsed time. Timings include simulator construction
and, on the warm path, checkpoint restore. The test reports wall time
separately because host load affects it.

The conversion test also requires misses for a decision at 89% and a
one-ULP change in the first NMOS transistor's `kp`. The second test
requires zero stale hits across 100 distinct changes to prefix inputs.
