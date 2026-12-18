## Native controller runner

Build with `cargo build --locked -p zams-vams --bin zams-veryl-runner`.
The binary reads one top from a source file, project directory or
`Veryl.toml`. Project mode uses the existing project manifest reader and
module index. Only the selected module body is compiled. The interpreter
runs directly on Veryl without any external compiler or simulator.

From the workspace root, try the 11-bit successive approximation controller.

```sh
cargo run --quiet -p zams-vams --bin zams-veryl-runner -- \
  --top Sar11 crates/zams-vams/tests/veryl/sar.veryl <<'INPUT'
step clk=1 rst=1
step clk=0 rst=0 start=1
step clk=1
step clk=0 start=0 cmp=1
step clk=1
save_state
quit
INPUT
```

The first trial drives 1024. Accepting it on the next rising edge sets
`code=1024` and drives 1536 for the next trial.

### Stdio and library API

The default mode and `--stdio` accept one whitespace-delimited command per
line. Each reply ends with a newline and is flushed immediately.

| Request | Reply |
| --- | --- |
| `step clk=1 data=42` | `outputs` followed by decimal `name=value` pairs in declaration order |
| `outputs` | Same reply without driving inputs |
| `save_state` | `state` and a hexadecimal binary image |
| `restore_state HEX` | Restored outputs with no clock transition |
| `quit` or EOF | Exit without a reply |

Input values are unsigned decimal integers. Omitted inputs hold their last
value. Unknown, duplicate or oversized inputs are errors. Source errors
include file and line. Errors go to stderr and terminate the peer with
a nonzero status.

In Rust use [VerylRunner::load], [VerylRunner::parse] or
[VerylRunnerContract::instantiate]. [VerylRunner::step] delivers inputs
atomically. [VerylRunner::save_state] stores a versioned little-endian
image with all signal words, previous input levels and startup state.
[VerylRunner::restore_state] validates size, source and top fingerprint,
checksum and bit widths before committing. A failed step or restore leaves
the previous state intact.

### Executable subset

* Use one flat module with input and output ports. The two-state data types
  are unsigned `logic` and `bit` with literal port widths from 1 to 64.
  Module-scope `var`, `let`, `const` and explicitly sized enums are supported.
  Internal widths can use earlier constants. Declare signals before use.
* Use `clock` or `clock_posedge` for a rising edge and `clock_negedge` for
  a falling edge. Plain `reset` means asynchronous active low in this
  runner. Explicit `reset_sync_high`, `reset_sync_low`, `reset_async_high`
  and `reset_async_low` select the other timing and polarity combinations.
  Supply clock and reset levels through inputs. Registers and input
  histories start at zero. An active asynchronous reset also triggers on
  the first delivery.
* `always_ff` infers a unique clock and, for leading `if_reset`, a unique
  reset. Use `always_ff (clk, rst)` to disambiguate. The runner first
  settles the delivered inputs, evaluates all triggered blocks against
  the same snapshot and commits writes together. Later writes within a
  block win on overlapping bits. Combinational outputs then settle again.
* `let`, `assign` and `always_comb` run in dependency order through
  zero-time delta cycles. Within a combinational block writes take effect
  immediately. Each signal has one driver. Every combinational path must
  assign every driven bit. Use defaults before conditional overrides.
  Feedback cycles, inferred latches and multiple drivers are errors.
* Branches support `if` and `else`, first-match `case` values and `switch`
  conditions. Selection expressions require a fallback. Use decimal and
  based literals, fill literals, unsigned arithmetic, logical, bitwise,
  comparison and shift operators, concatenations, dynamic bit indices and
  constant `[high:low]` slices. Arithmetic wraps to the evaluation width,
  assignments truncate to the target width and shifts by 64 or more yield
  zero. Guard divisions against zero, including at startup.
* Delays, parameters, simulation tasks, hierarchy, four-state values,
  raw bidirectional ports, signed types, arrays, procedural declarations
  and loops are outside this subset.

### Zams co-simulation

The current `zams cosim` command backend checks an ANSI port declaration
before it spawns a peer. Use `--emit-ports` to write that declaration next
to the source, with the same base name and a `.ports` extension. The runner
checks the declaration against the source on launch. Regenerate it after
changing ports. Only the `.veryl` file supplies executable logic.

With both executables on PATH, run the closed-loop SAR fixture from the
workspace root.

```sh
work=$(mktemp -d)
cp crates/zams-vams/tests/veryl/{sar.veryl,plant.sp,pins.json} "$work/"
cd "$work"
zams-veryl-runner --top Sar11 --emit-ports sar.veryl > sar.ports
zams cosim --netlist plant.sp --connect pins.json --top Sar11 \
  --sv sar.ports --sv-backend cmd --sv-bin zams-veryl-runner \
  --mode event --event-log sar.events
```

The pin map binds every input in `a2d` and the driven outputs in `d2a`.
Bus nodes are listed least significant bit first. The runner reads the
map order, bus ranges, stop tick and optional sample period from the
CLI's generated harness. It never compiles or simulates that harness.
The standalone stdio and explicit event modes need no declaration file
or harness.

To run the end-to-end regression from the workspace root, build both
binaries and run `bash crates/zams-vams/tests/veryl/cosim.sh`. It clears
PATH for both processes and compares event logs, trajectory hashes and
uniform-grid waveform bytes across event, sampled and restored runs.
The 0.714111328125 V input should produce code 1462 at 122 ps.

### Event protocol

A host can also launch the peer directly, for example with
`--top Sar11 --event --stop 140 --a2d clk:1 --a2d rst:1 --a2d cmp:1
--a2d start:1 --d2a done:1 --d2a busy:1 --d2a dac:11 sar.veryl`.
The peer opens each tick with `ZAMS_COSIM TICK`, reads one binary sense
word, replies with `ZAMS_COSIM TICK DRIVES`, then reads the granted next
tick. The final grant repeats the stop tick. In command backend event mode
it also negotiates private renewals using `ZAMS_COSIM_RENEW_V1`.
With `--period` the peer instead expects zero acknowledgments and advances
by the given number of ticks, capped at the stop. The first map entry
occupies the low bits. Each wire word is printed most significant bit
first, with a single zero for an empty bus. Split pads append pre-delivery
and pre-register drive words. ADC capture appends strobe and code.
Real-valued ports and VPI are unsupported.

The host's `--save-at` and `--restore` use the existing co-simulation
transcript replay. The standalone checkpoint commands save just the
digital machine and can resume in another process with the same source.
