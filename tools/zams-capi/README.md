# Legacy libzams ABI 2 and pyzams

This checkout no longer builds or ships `libzams`. For new integrations,
use the [Zams CLI](../../docs/cli.md). The [C99 header](include/zams.h),
[Python wrapper](../../python/pyzams.py) and examples below are for users
who already have a compatible ABI 2 shared library.

## Run the Rust regressions

The CLI unit test harness compiles the session fixtures in `src/` and
`tests/rust/`. The two files under `ffi/` contain Rust tests and helpers
for diagnostics, session isolation and layout rejection. They export no
C functions. Run these checks from the repository root without a shared
library or extra Cargo features.

```sh
cargo test --offline --locked -p zams-cli --lib session_tests::
cargo test --offline --locked -p zams-cli --lib batch_plan::snapshot_tests::
```

## Use an existing library on Linux

Set `libdir` to the absolute directory containing your external
`libzams.so`. Python loads it by name through the system loader. From the
repository root, run the following in the shell you use for the examples.

```sh
libdir=/absolute/path/to/library
export LD_LIBRARY_PATH="$libdir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export PYTHONPATH="$PWD/python${PYTHONPATH:+:$PYTHONPATH}"
```

[pyzams.py](../../python/pyzams.py) needs only Python's standard library.
With NumPy installed, each vector is a read-only float64 array. Otherwise
it is a read-only memoryview of native doubles.

```python
from pyzams import ZamsSession

with ZamsSession(threads=4) as session:
    session.source_text("""Divider
.param top=1k
V1 in 0 2
R1 in out {top}
R2 out 0 1k
.save v(out)
.op
.end
""")
    session.set_temp(45)
    session.set_param("top", 3000)
    voltage = session.run_op().vector("v(out)")

print(voltage[0])  # approximately 0.5 V
```

The buffer owns a reference to its result. Keeping a slice keeps the entire
native result alive, even across a new run, source change or session close.
Use `list(voltage)` to retain a small independent copy. Catch `ZamsError`
and inspect its `status` for the integer code from [zams.h](include/zams.h).
The status and message survive a pickle round trip between worker processes.

## Input and numerical contract

- Supply UTF-8 SPICE with the usual title line and a self-contained circuit.
  `source_file(path)` also snapshots eager file-relative includes. A successful
  load clears edits. A failed load or edit leaves the previous state intact.
- Use `set_param` on a named root parameter and `set_temp` in degrees Celsius
  above absolute zero. The solver elaborates dependent expressions for each
  point. Choose a worker budget of 1–20.
- `run_op()` can synthesize an operating point. For `run_dc()`, `run_tran()`
  and `run_ac()`, declare one matching card. Use `.save` to select signals.
  Inspect `result.names` for the exact labels. Time is `time_s`, a single
  DC sweep uses `source_value`, and AC returns `frequency_hz` plus separate
  `real(v(out))` and `imag(v(out))` columns. Multiple curves with the same
  schema include their sweep coordinates.
- A violated or undecidable `.assert` or an unresolved `.meas` fails the
  corresponding analysis. C returns `ZAMS_E_SOLVE` with a null result and
  details in `zams_last_error`. Python raises `ZamsError`. You can edit the
  parameters and rerun the same session.
- This interface accepts the solver's SPICE subset with simple voltage and
  branch current probes. Sessions skip startup files and reject `.control`
  before execution. Use the CLI for scripts, Spectre, `.lib`, deferred
  includes, file-backed waveforms, external networks, OSDI, installed model
  engines or CLI-specific probe expressions. Use trusted inputs.

## Atomic patches and cold verification

`patch_param(name, value)` and `patch_params(mapping)` validate a complete
set of absolute overrides before committing it. A batch accepts up to 1024
distinct, case-insensitive root names including `temp` in degrees Celsius.
Values must be finite. Unknown names, duplicate names, invalid temperatures
and failed elaboration leave all previous edits intact. Validation visits
each sweep point. Convergence is checked when the analysis runs.

```python
from pyzams import ZamsSession

with ZamsSession() as session:
    session.source_text("""Divider
.param top=1k bottom=2k
V1 in 0 1
R1 in out {top}
R2 out 0 {bottom}
.dc V1 0 1 0.1
.save v(out)
.end
""")
    session.patch_params({"bottom": 1500, "temp": 45})
    for top in (900, 1100, 900):
        session.patch_param("top", top)
        print(session.run_dc(verify_cold=True).vector("v(out)")[-1])
```

`eval(analysis, verify_cold=True)` works for `op`, `dc`, `ac`, `tran`, `sp`
and `noise`. The corresponding `run_*` methods and the `sp()` and `noise()`
aliases accept the same flag. To verify every such call, set
`verify_cold=True` on `ZamsSession` or `ZamsSessionPool`. Clones and borrowed
callback sessions inherit that setting.

The session retains the last expanded input and its parsed deck. Sourcing
identical cards reuses that parse and clears edits. Each evaluation rebuilds
the circuit from the current parameters, with no numerical state carried
between runs. Verification independently reparses the in-memory input,
replays the exact overrides and worker count, and solves again. This also
works after included files disappear. Every column name, position, length
and double bit pattern must match, including axes and signed zero. A mismatch
raises `ZamsError` with `ZAMS_E_SOLVE` before any result is returned.

The additive ABI 2 functions are `zams_session_patch_param`,
`zams_session_patch_params` and `zams_session_eval`. The latter accepts a
`ZAMS_ANALYSIS_*` code, a 0 or 1 verification flag and optional typed
transient noise settings. See [zams.h](include/zams.h) for the signatures.

## Clone sessions and sweep in parallel

`session.clone(threads=1)` shares the parsed deck and copies the current
parameter and temperature settings. The parent and its clones can run,
change decks and close independently. In C, pass the loaded session, the
new worker count and an empty handle slot to `zams_session_clone`.

```python
from pyzams import ZamsSessionPool, ZamsTask

pad = """Matched attenuator
.param r=150
P1 a 0
P2 b 0
Ra a 0 {r}
Rb b 0 {r}
Rs a b 37.5
.sp lin 5 1k 5k 0
.end
"""
tasks = [ZamsTask("sp", {"r": r}) for r in (130, 150, 170)]
with ZamsSessionPool(pad, workers=2, threads_per_worker=1, max_in_flight=4) as pool:
    rows = pool.run_sweep(tasks)
for row in rows:
    print(row.index, row.result.vector("s_2_1_re")[0])
```

Pass a multiline SPICE string or a file path. The pool loads one template,
then clones it once per worker. Each task starts with the original deck
settings. If a task omits a previous edit, the worker takes a fresh clone
without reading or parsing the deck. Use `ZamsTask(analysis, params, temp)`,
a mapping with those fields or plain parameter mappings and a common
`analysis=` argument to `run_sweep`. Analyses are `op` (default), `dc`,
`tran`, `ac`, `sp` and `noise`. Temperature is in degrees Celsius.

`map(tasks)` also accepts sweep tasks. For custom work, use
`map(function, items)` with a function that takes a borrowed session and
one item. Use the session only inside the callback. Both APIs return a list
of `ZamsTaskResult(index, result)` in input order. Exceptions propagate after
outstanding work drains. The pool limits pending jobs to `max_in_flight`
(default twice the worker count). The returned list retains all results.
Use a context manager or `close()` to join threads and release sessions.
Calling `close()`, `map()` or `run_sweep()` on the same pool from a callback
or task iterator raises `RuntimeError` immediately.

`workers * threads_per_worker` must fit within `os.cpu_count()`. Each session
uses 1–20 threads. Only `isolation="thread"` is available. Process isolation
over `zams rpc --stdio` is deferred to V13-3b.

## Sweep one analysis over parameter sets

`pool.sweep_params(param_sets, analysis="op", verify_cold=False)` takes an
iterable of nonempty parameter mappings. It returns a list of `ZamsResult`
plots in input order. The shortcuts are `sweep_op`, `sweep_dc`, `sweep_ac`,
`sweep_tran`, `sweep_sp` and `sweep_noise`. Each takes the same mappings and
verification flag. Use `run_sweep` for mixed analyses and indexed task results.

```python
from pyzams import ZamsSessionPool

divider = """Divider
.param top=1k bottom=2k
V1 in 0 1
R1 in out {top}
R2 out 0 {bottom}
.save v(out)
.end
"""
points = [{"top": 1000 + i * 10} for i in range(64)]
with ZamsSessionPool(divider, workers=2, threads_per_worker=2) as pool:
    plots = pool.sweep_op(points, verify_cold=True)
print([plot.vector("v(out)")[0] for plot in plots])
```

Each mapping is copied before the iterator advances. All keys are literal
parameter names, including `analysis` and `params`. Use `temp` for temperature.
Workers call libzams through ctypes with the GIL released. Each point commits
one atomic patch on a clean clone and releases the clone on success or error.
Only cold verification reparses the deck. A failed patch or solve raises
`ZamsError` with the zero-based point index and the original status. Outstanding
work drains before the exception reaches the caller. The same pool can be
used again. The submission limit and re-entry guard also apply to these calls.

## Operating point sensitivities

One DC adjoint computes the signed derivatives of a node voltage at the
current session settings. Pass a node name, `v(node)` or `v(node,ref)`.
The probe need not appear in `.save`. For the divider above, setting equal
resistors gives 0.5 V and a normalized top-resistor sensitivity of −0.5.

```python
from pyzams import ZamsSession

with ZamsSession() as session:
    session.source_text(divider)
    session.patch_param("top", 2000)
    rows = session.op_sens("v(out)", params=["top", "bottom", "v1.dc"])
print(rows["top"])  # nominal, sensitivity and normalized
```

Omit `params` to get all flattened solver axes in card order, such as `r1`,
`v1.dc`, `m1.w` and `m1.l`. MOS1 dimensions use metres. An explicit sequence
of 1–1024 distinct case-insensitive names preserves request spelling and
order. A root parameter takes precedence over a same-named element in an
explicit selection. The result is a detached dictionary. Each entry gives
the nominal parameter value, `sensitivity` in volts per parameter unit, and
`normalized` equal to `p * sensitivity / V` or `None` at zero volts.

Use one deck point without `.sp`, `.noise`, assertions or measurements.
A `.dc` card can be present.
The derivative is taken at the nominal bias with current edits applied.
On flat decks, explicit root parameters can drive plain R/C/L values,
independent DC sources, E/G gains and MOS1 W/L. Group expressions containing
spaces and use arithmetic with `+`, `-`, `*` and `/`. The chain rule sums
all uses. Unsupported mappings, including use in another parameter definition,
model cards, temperature derivatives and subcircuit bindings, fail the entire
request. Flattened axes remain available independently of this mapping.

In C, call `zams_session_op_sens` with a counted name array or `NULL, 0` for
all flattened axes. Each result vector is named for one parameter and holds
the same three numbers in order. A zero probe voltage gives two numbers.
Keep the result alive while using any views and call `zams_result_free` once.

## Frequency-domain ports and noise

- `session.sp()` runs a single `.sp` card. Read `frequency_hz` and pairs such
  as `s_2_1_re` and `s_2_1_im` for the transmission from port 1 to port 2.
  Y and Z use the same numbering and appear when the conversion exists at
  every frequency. Batch SP rejects mixed mode and explicit SP noise parameters.
- `session.noise()` runs a single `.noise` card. It returns `frequency_hz`,
  `output_psd` and `input_psd` plus cumulative RMS `onoise_total` and
  `inoise_total`. Integration starts at zero at the first frequency of each
  curve and uses power-law interpolation between positive samples.
- Both use the embedded batch dependency checks after parameter substitution
  at every point. Keep typed transient noise, watches and snapshots on decks
  without `.sp`, `.noise`, assertions or measurements.

## Fork a transient and watch for failure

```python
from pyzams import MustCrossBy, ZamsSession

with ZamsSession() as session:
    session.source_text("""Switched load
.param load=1k
V1 in 0 pulse(0 1 1n 1n 1n 30n 50n)
R1 in out 1k
Rload out 0 {load}
C1 out 0 1p
.tran 0.1n 10n
.end
""")
    mark = session.snapshot(2.5e-9, editable=["Rload"])
    noisy = session.run_tran(noise_fmax=1e9, noise_seed=42,
                             noise_scale=1.0, noise_flicker=False)
    print(noisy.report["waveform_hash"])

with mark:
    watch = MustCrossBy("out", 0.6, deadline=4e-9)
    edits = [{"load": r} for r in (500, 1000, 2000, 4000)]
    for report in mark.fork_many(edits, watch=watch, threads=4):
        print(report["passed"], report["abort_time"], report["violated_clause"])
    branch = mark.fork_result(edits[-1])
    print(branch.vector("v(out)")[-1], branch.report["prefix_steps"])
```

Use a single `.tran` point. The snapshot owns the bias and accepted state at
`t_fork`, including charge and integration history. Declare the names of
simple resistors and DC current sources that can change. They use Norton
ports from the initial bias onward. Each edit mapping sets absolute root
parameter values at the fork. Changes to undeclared devices, topology or
analysis settings fail. Omit `editable` to replay the unchanged suffix.

`session.run_watch(spec)` watches from bias. `mark.fork(params, watch=spec)`
watches from the right limit at the fork. Both return dictionaries.
`NoRailCollapse(probe, min_voltage, after_t)`, `MustCrossBy(probe, threshold,
deadline, rising=True)` and `SettleWithinBy(probe, target, band,
hold_duration, deadline)` use elapsed seconds and node names. The solver
observes accepted endpoints and stops at irreversible failure. A failure at
the horizon has `passed=false` and `aborted=false`. An early failure records
absolute `abort_time` and the zero-based `violated_clause`. The waveform hash
covers accepted times and all solution rows, including the initial sample.

`fork_result()` and typed noise runs expose accepted time and voltage
vectors, limited to 8 million values. Ordinary `run_tran()` keeps the print
grid and accepts a legacy `.trannoise` card with `key=value` fields. On the
new paths use only typed noise settings. Pass `noise=TransientNoise(...)`
to `snapshot` or `run_watch`. A positive frequency in Hz sets the noise
clock, with at most 10 million cells. The unsigned 64-bit seed and
nonnegative scale are local to the call. Set `noise_flicker=True` to allow
declared nonzero KF sources. An editable resistor cannot supply thermal
noise, so noisy snapshots permit editable DC current sources only.

## Estimation, failure modes and incremental circuits

```python
from pyzams import EcoGraph, ZAMS_GROUND, danskin_mpp, delta_eco, mfmc

def measure(tier, sample_id, x):
    return (x[0] + 0.05 * x[0]**2, 10) if tier == 0 else (x[0], 1)

estimate = mfmc(measure, [1.0], seed=42, budget=2000, threads=4)
print(estimate["mean"], estimate["variance"], estimate["ci95"])

def margin(u, p):
    return p[0] - u[0], [-1.0], [1.0]

failure = danskin_mpp(margin, [6.0], dimension=1)
print(failure["beta"], failure["u_star"], failure["smoothness"])

def load(r):
    return EcoGraph([1], [("I", 0, ZAMS_GROUND, 0, 1e-3),
                          ("R", 0, 0, ZAMS_GROUND, r)])

eco = delta_eco(load(1000), load(1100), step_s=1e-9, steps=10)
print(eco["mode"], eco["cone_ratio"], eco["cert_hash"])
```

- MFMC pairs tiers by sample ID and excludes pilot draws from the estimate.
  Supply finite values and positive deterministic costs. The budget and
  budget divided by cost are capped at one million. `rho` covers the input tiers.
  `alpha` and `samples` follow the retained `tiers`. An undefined speedup
  becomes JSON null.
- The MPP callback returns a safety margin and its partial derivatives with
  respect to standard normal draws and design parameters. Positive means
  safe. Check `active_modes` and `smoothness` before using a gradient.
  `eval_count` includes every solver probe. Both analyses can invoke
  callbacks concurrently. Python exceptions propagate after workers join.
- `EcoGraph` takes node counts per block, devices and optional ports.
  Write devices as `(kind, block, p, n, *values)`. Kinds are `R`, `C`, `D`,
  `I`, `V`, `IPULSE` and `VPULSE`. Ports use
  `(src_block, src_node, dst_block, dst_node, value, reciprocal)` with
  directed transconductance or reciprocal resistance. See
  [zams.h](include/zams.h) for SI units and allocation limits. The delta
  run reuses certified blocks. A separate cold solve measures `peak_err_v`.
  The certificate hash covers the edited graph, waveform and residuals.

## C ownership and verification

Include [zams.h](include/zams.h), link with `-lzams` and check
`zams_abi_version()` against `ZAMS_ABI_VERSION`. Serialize calls on each
session. Different sessions can run concurrently. On failure, copy the
session error before the next call. The caller must pass valid buffers and
live handles and release each successful result and session exactly once.
Vector names, data and the optional `zams_result_json` string belong to the
result until `zams_result_free`.

ABI 2 retains the ABI 1 functions. Zero-initialize new configurations and
set `struct_size` to the complete C size. Python checks the layouts and
ground sentinel on import. Snapshot IDs remain valid independently of the
source session. Give each concurrent fork its own result slot and error
buffer. Free the ID once with `zams_snapshot_free`. In-flight calls keep
their own reference. The library requires Rust panic unwinding and catches
panics at the ABI boundary. Foreign callbacks must signal failure by return
code and must never unwind through C.

The [C99 smoke test](tests/smoke.c) checks borrow lifetimes. The
[analysis tests](tests/analyses.c), [RF tests](tests/rf_pool.c) and
[adjoint tests](tests/op_sens.c) exercise the ABI and clone isolation.
The [Python certification tests](../../python/test_batch_sens.py) compare
every output bit across 64 points and the 1×4, 2×2 and 4×1 worker splits on
hosts with four CPUs. They check MOS1 derivatives against central differences
with relative step `1e-5` and relative error limit `1e-6`. Run the following
from the repository root with the external library configured as above.
The C checks take its absolute path and verify the exported symbols.
The Python comparisons also need a built `zams` executable on `PATH`.

```sh
tools/zams-capi/tests/check.sh "$libdir/libzams.so"
ZAMS_BIN="$(command -v zams)" python3 -m unittest discover -s python -p 'test_*.py' -v
```
