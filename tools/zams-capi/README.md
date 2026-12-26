# libzams and pyzams

Run SPICE analyses in the calling process. This standalone Cargo workspace
uses the CLI's SPICE reader, scalar overrides, batch solver and numeric plot
samplers. Each run builds a fresh circuit from the session's parsed cards.
It never invokes a CLI process or publishes plots to disk.

## Build on Linux

Run these commands from the repository root with the workspace dependencies
already cached. The companion lockfile pins the same three external crates.

```sh
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$PWD/tools/zams-capi/target}"
cargo build --manifest-path tools/zams-capi/Cargo.toml --locked --offline --release
export ZAMS_LIB="$CARGO_TARGET_DIR/release/libzams.so"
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

## Input and numerical contract

- Supply UTF-8 SPICE with the usual title line and a self-contained circuit.
  `source_file(path)` also snapshots eager file-relative includes. A successful
  load clears edits. A failed load or edit leaves the previous state intact.
- Use `set_param` on a named parameter and `set_temp` in degrees Celsius above
  absolute zero. These apply the CLI's scalar `--set` and `--temp` semantics.
  Compare against a fresh `zams deck.sp --threads N -o result.npy` using the
  same build, edits, solver environment and worker budget (1–20).
- `run_op()` can synthesize an operating point. For `run_dc()`, `run_tran()`
  and `run_ac()`, declare one matching card. Use `.save` to select signals.
  Inspect `result.names` for the exact labels. Time is `time_s`, a single
  DC sweep uses `source_value`, and AC returns `frequency_hz` plus separate
  `real(v(out))` and `imag(v(out))` columns. Multiple curves with the same
  schema include their sweep coordinates.
- Sessions skip startup files and reject `.control` before execution. Use
  the CLI for scripts, Spectre, deferred includes, file-backed waveforms,
  external networks, OSDI or installed model engines. Use trusted inputs.

## C ownership and verification

Include [zams.h](include/zams.h), link with `-lzams` and check
`zams_abi_version()` against `ZAMS_ABI_VERSION`. Serialize calls on each
session. Different sessions can run concurrently. On failure, copy the
session error before the next call. The caller must pass valid buffers and
live handles and release each successful result and session exactly once.
Vector names and data belong to the result until `zams_result_free`.

The [C99 example](tests/smoke.c) also checks that re-sourcing and closing a
session do not invalidate existing borrows. Run the tests from the root with
the environment above. The CLI is needed only for reference comparisons.

```sh
cargo test --manifest-path tools/zams-capi/Cargo.toml --locked --offline --release
cargo build --locked --offline --release -p zams-cli --bin zams
tools/zams-capi/tests/check.sh
ZAMS_BIN="$CARGO_TARGET_DIR/release/zams" python3 -m unittest python/test_pyzams.py
```
