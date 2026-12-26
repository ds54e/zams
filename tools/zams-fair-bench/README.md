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

## What the times mean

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

All timed cases use the same `--netlist`. The harness passes arguments directly
and sets `LC_ALL=C` and `OMP_NUM_THREADS` for each child. Use trusted decks,
binaries and model libraries.

* `--zams EXE` runs `sim` with an explicit preset and thread count, selected
  voltage probes, `--wave-grid accepted` and binary `--raw-out`. Use
  `--osdi-override FILE` to pass a library via `--osdi FILE` to Zams only.
  `--profile` instruments **every measured Zams run**. Its five `startup_timings`
  fields appear in JSON, with medians in Markdown. Profile time stays in the
  wall measurement.
* `--ngspice EXE` runs `ngspice -n -b -r` on a temporary deck with the original
  title and body, requested `.save` signals and `set num_threads=N`. The working
  directory is the input deck's parent. Both `default` and `klu` run unless
  `--ngspice-modes` selects one. KLU adds `.option klu` and requires confirmation
  from the simulator. Use a single transient without `.control` or solver and
  thread overrides. Native output must contain only time and the requested
  signals. Remove additional saves such as `.save all`.
* `--command gpu 8 ./run-gpu` calls `./run-gpu DECK OUTPUT 8` for each timing.
  The two paths are absolute. The wrapper must launch a full simulation, wait
  for completion, write a fresh CSV or RAW file to OUTPUT and propagate failure.
  Include initialization, model load, transfers and export in the wrapper.
  The harness cannot verify work performed inside a proprietary executable.
* `--csv commercial 4 run.csv` imports an existing CSV or RAW with a declared
  thread count for accuracy only. Imports have no timing or speedup. With an
  imported reference, live cases alternate in forward and reverse order and
  have no paired ratios. Repeat `--command` or `--csv` with distinct case names.

## Accuracy contract

Use unquoted numeric CSV with a header such as `time_s,v(out),code`, or one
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
* All three error budgets default to zero and are inclusive. Every repetition
  must pass. Reports show the worst value of each metric. The first reference
  waveform stays fixed. Within each native preset or solver mode every thread
  count and repeat must reproduce the exact binary64 bits of time and every
  selected signal, including signed zero. RAW header timestamps are ignored.
  Single-thread-count rows make no cross-thread parity claim.
