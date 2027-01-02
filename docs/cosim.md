# Mixed-signal co-simulation

## Do this first

1. Verify the matching [companion runner archive](#install-prebuilt-companion-runners) against SHA256SUMS. On Linux install `zams-xezim` beside `zams`. Alternatively install Icarus (`iverilog` and `vvp`), including on native Windows.
2. In an empty POSIX shell directory, paste the block below. It creates the complete SPICE load, SystemVerilog driver and v3 pin map. No PDK is needed.
3. Check `v(pad)` for **1.0 V**. The Norton source drives 1.2 V through 200 Ω into 1 kΩ. The other pins test release resistance.

```sh
cat > load.sp <<'SPICE'
Pad loads
Vdd vdd 0 1.2
R1 vdd p 1k
R2 vdd q 1k
R3 pad 0 1k
.tran 1p 10p
.end
SPICE

cat > dut.sv <<'SV'
`timescale 1ps/1fs
import zams_norton_pkg::*;
module dut(output wire p, q, inout norton_net pad);
  assign p = 1'bz;
  assign q = 1'bz;
  assign pad = norton_thv(1, 1.2, 200.0);
endmodule
SV

cat > pins.json <<'JSON'
{
  "schema_version": 3,
  "structure": {
    "auto_connect": true,
    "domains": {"io": {"vdd": "vdd", "r_off": 1000}},
    "ports": {
      "d2a": [{"port": "p", "node": "p", "rz": "inf"}],
      "io_udn": [{"port": "pad", "node": "pad"}]
    }
  }
}
JSON

zams cosim load.sp dut.sv --top dut --connect pins.json \
  --probe 'v(p),v(q),v(pad)' --no-wave
```

Check the last three lines of output.

| Probe | Expected voltage | Why |
| --- | ---: | --- |
| `v(p)` | 1.2 V | `"rz": "inf"` opens the logic driver in state Z. Only the pull-up remains. |
| `v(q)` | 0.6 V | The domain's 1 kΩ `r_off` forms a divider with the 1 kΩ pull-up. |
| `v(pad)` | 1.0 V | The enabled `norton_net` driver supplies 1.2 V through 200 Ω to a 1 kΩ load. |

For MAP v3 or v4, use a positive finite `r_off` in ohms for the domain
and override `rz` on pins that must float. For a Norton driver, set the
first argument of `norton_thv` to zero to release it. Remove `--no-wave`
to record waveforms and the event log.

Initial DC Norton coefficients must match within `1e-15 + 1e-12 * max(abs(declared), abs(actual))`. Larger errors give `COSIM-DC-MISMATCH`. Omit DC fields to start released.

Logic outputs start released for the first analog sample. For an
output-only DUT with known, instantaneous drives, Zams can recompute DC
with those drives before starting the transient. For example, a high
PMOS gate then leaves a resistively discharged load capacitor empty.
A direct pull to either rail or an explicit `.ic` in the same component
takes precedence over this automatic bias.

With feedback, unknown drives, finite slew or stateful models, the first
exchange preserves the charge and flux from the released operating point.
`COSIM-DC-RELEASED` lists pins whose active drives disagree with that bias
and share a component with storage. Use `pull_up_ohm`, `pull_down_ohm` or
`.ic` to specify the intended startup state.

A purely resistive pad on fixed supplies leaves independent analog storage
under adaptive control. A pad with a capacitive load or a switch controlling
a capacitor keeps the group's shared replay mesh. Independent components
still receive local backward Euler ramp and trapezoidal current corrections.
For separate adaptive meshes, put the circuits in separate analog islands.

## Pin map

`zams cosim --connect pins.json` reads one JSON object. See `zams cosim --help map` and the [parser](../crates/zams-cli/src/cosim/map.rs). Map version, runner protocol and [check manifest](checks.md#check-manifest-v2) are independent.

See [fields](cosim-checks.md#map-migration) and [AC and stability](cosim-checks.md#frozen-ac-and-loop-stability). Root `power_domains` requires v4.

| Field | Contract |
| --- | --- |
| `schema_version` | Integer 3 or [4](cosim-checks.md#map-v4). Older maps exit 3 with JSON Pointer moves |
| `sample_ps`, `probes` | Positive integer ps, default 1. List nodes or `V(node,ref)`. Uniform grid limit 10,000,000 rows |
| `islands`, `instance` | [Map decks and extraction files](contract.md#independent-analog-islands). Use `island.node`, one stop time and local probe pairs. Instance overrides top scope |
| `d2a`, `a2d` | Arrays of objects with `port` and `node` or LSB-first `nodes` (SV right bound first). Probes use declared indices. DUT outputs drive analog, DUT inputs sense analog |
| `acmi`, `io`, `inout` | Infer crossings from HDL with `acmi`. Split pads use `out`, `oe`, `in` and `node`. A scalar raw inout wire uses `port` and `node` |
| `d2a_real`, `a2d_real` | Drive a node using `port` with `r_ohm` or `r_port`, or `g_port` with `j_port`. Sense with `port` and `node`, optionally `ref_node` and `delta_abs` or `delta_rel` |
| `io_real`, `io_udn` | Real pairs use `v_in` with `v_out` and resistance or `g_out` and `j_out`. Map a `norton_net` using `port` and `node` or `nodes` (up to 256) |
| `domains`, `rules` | Objects keyed by name. Select `domain` or `rule` on a pin. Name `vdd` and `vss` rails explicitly to disambiguate. Defaults without domains are `vdd` and `0` |
| electrical settings | Numeric `vdd` (positive volts), numeric `vss` (0), `r_on`, `r_off` (positive finite Ω), `t_rise`, `t_fall` (seconds), `mode` (auto, logic, real, norton_net) or boolean `norton_net`, string `rz` such as `"inf"` |
| `auto_connect` | Boolean, default false. For automatic matching use a single deck with resolvable digital port names |
| `connectmodules`, `vams` | Array of map-relative Verilog-AMS paths for named connectmodules. `vams` entries take `island` with `typed` and `top` or `driver` and `module` |
| `checks.setup_hold`, `checks.pulse`, `checks.non_overlap` | See [binding limits and report-only checks](cosim-checks.md) |
| Measurement inputs | `jitter` with `node` and `period_ps`, `structure.captures.adc` with `code` and `strobe`, `report.adc_spectrum` with `samples` and coherent odd `bin`, `power_rails` array with `name`, `node` and `branch` |

In an `amsd` configuration, `ie` cards that use `vlo` or `vhi` must specify
or inherit a fixed `vsup`. Thresholds are inherited in volts. A child with
`vsup=1.8` still uses a parent's `vhi=0.8` at 0.8 V. Use `low_ratio` or
`high_ratio` for a threshold that scales with a live supply.

Map at least one port or measurement. Here is a manual map.

```json
{"schema_version":3,"structure":{"settings":{"vdd":"dd"},"sample_ps":1,
 "ports":{"d2a":[{"port":"dac","nodes":["b0","b1"]}],"a2d":[{"port":"cmp","node":"out"}]}},
 "observe":{"probes":["out"]}}
```

A more specific `rz` overrides release resistance. Keep `trise_ps` and `tfall_ps` in picoseconds.
Use `tx_ps` for the receiver delay in picoseconds. A nonzero `tx_x_ps`
overrides that delay for transitions to X. Shared defaults and rules can
serve both directions. Setting either delay directly on a `d2a` port gives
exit 3. The IE report shows zero receiver delay on output drivers.

## Optional auto-connect

Pass the map with `--connect pins.json`. With `"auto_connect": true`,
individual bindings are optional for matching names in a single deck.
Explicit bindings take priority. Here Zams connects `q` automatically and
uses the explicit bindings for `p` and `pad`. Preview the connections
without running a simulation.

```sh
zams cosim load.sp dut.sv --top dut --connect pins.json --ie-report
```

Expect `auto_connected=1 explicit=2`. Matching ignores case and accepts
`data[0]` or `data_0` for a bus bit. Map ambiguous names explicitly.
**Breaking change** — Auto-connect now matches `vss` and `gnd` by name.
Previously skipped ports now produce an `unmatched` error if the deck has
only node `0` for the return. Bind the input explicitly,
for example with `{"port":"vss","node":"0"}` in `a2d`.
Auto-connect needs literal bounds even on explicit pins.
For a manual map, remove `auto_connect` and add
`{"port":"q","node":"q"}` to `d2a`.

Manual `a2d` and `d2a` maps require literal packed bounds. Replace
`[W:1]` or `[0:W-1]` with the actual indices to avoid `COSIM-WIDTH`.
A hidden typedef range assumes `[width-1:0]`.

Connect top-level inputs in `structure.ports` or assign them in
`structure.bindings`. For example, `{"tie":{"en":1},"use_default":["rst"],"open":["scan_*"]}`
ties `en` high, uses the declared default for `rst` and leaves matching
scan inputs open. Name defaulted inputs explicitly. A wildcard covering
one gives `COSIM-INPUT-UNBOUND`. Check the resolved `input_bindings` in JSON.

## Choose a digital backend

For SV, `--digital-backend auto` tries `zams-xezim` beside the CLI,
then `zams-xezim` and `xezim` on `PATH`, then Icarus. Discovery skips
candidates whose `-V` probe fails or does not report Xezim 0.12.0 or later.
Explicit `--digital-backend xezim` checks the same minimum and reports
`COSIM-XEZIM-VERSION` on a failed or incompatible banner.

Both modes check four RTL results before using Xezim. Stock 0.12.0
returns incorrect bytes and stops the run with `COSIM-XEZIM-RTL`.
Install the [patched companion](../tools/zams-cosim-xezim/README.md)
or a fixed upstream release. Zams caches results by executable SHA-256.
For a SystemVerilog top with VHDL dependencies, select Xezim and list
the VHDL sources in the project file passed with `-f`.

Compile or simulation errors stop the run. Pin Icarus with
`--digital-backend icarus`. On Unix, `--tick 1fs` defaults to VPI
and automatic backend selection prefers Icarus for `io_udn` unless
`structure.portable_udn` is explicitly true. See the
[Xezim guide](../tools/zams-cosim-xezim/README.md) for portable mode.
Celox and `--digital-backend cmd` use V4 at all ticks regardless of
`--sync`. Packaged `zams-` runner names take priority on `PATH`.
For a wrapper that runs the generated SV harness, use
`--digital-backend sv-cmd --digital-bin PATH`. The wrapper receives
`-s TOP` followed by the compiler arguments, sources and harness.

| Controller | Options for `zams cosim` | Executable |
| --- | --- | --- |
| SystemVerilog | `--sv controller.sv` | `zams-xezim`, `xezim` or Icarus |
| Veryl | `--veryl controller.veryl` | [celox-cosim](../tools/zams-cosim-celox/README.md) |
| SystemVerilog on Celox | `--sv controller.sv --digital-backend celox` | [celox-cosim](../tools/zams-cosim-celox/README.md) |
| SystemVerilog on Verilator | `--sv controller.sv --digital-backend verilator` | `verilator` |
| Veryl and SystemVerilog | `--veryl core.veryl --sv wrapper.sv` | [celox-cosim](../tools/zams-cosim-celox/README.md) |

`--veryl` also accepts a directory or `Veryl.toml`. It selects Celox by default.
Remove `--digital-backend veryl` or replace it with `--digital-backend celox`.
The retired option exits with code 3, even if an old runner is installed.
If Zams cannot find Celox during automatic selection, it stops with
`COSIM-BACKEND-MISSING` without trying another backend.
See [controller limits](limits.md#external-digital-controllers).

Celox skips test descriptions marked with `#[test(...)]`.
It rejects inline SV in the RTL, whether written as `embed (inline) sv` or
`include (inline, "checks.sv");`. Celox also rejects Veryl `final` blocks and
`initial` blocks with statements other than direct `$readmemh` calls. Use
`$assert` in `always_comb` for parameter checks and in `always_ff` for clocked
checks. A failed assertion gives exit 4 in `cosim`.

An immediate SV assertion that calls `$error` gives exit 4 in `cosim`.
Verilator builds enable assertions. Celox sends DUT messages to stderr.
For Icarus, Zams recognizes the simulator's error location and time/scope
lines even when the process exits successfully. In Monte Carlo runs, a
digital simulation error marks that trial `failed` and other trials continue.

In studies and MC summaries, only logic 0 and 1 supply numeric measurements
for a final `d(port)` probe. X and Z are unresolved and cannot satisfy numeric
limits. Raw MC rows and waveform recordings retain all four logic states.

**Zams v0.82.0 still supports the deprecated Verilator backend.** Selecting
`--digital-backend verilator` prints one warning to stderr per invocation.
The warning leaves stdout (including `--json`) and the exit code unchanged.
Removal is planned for v0.83.0, subject to qualification. Use
`--digital-backend celox`, `--digital-backend xezim` or `--digital-backend icarus`.

DPI builds require Verilator, Make and a C++ compiler. Use `--sv` or `-f`
with `--sync sv`. This backend rejects `--veryl` and `--sync vpi`.
Select the compiler with `--digital-bin PATH`.

Verilator DPI uses two-state pins. A literal `1'bz` or `1'bx` can become
zero before the analog bridge sees it. Use Xezim or Icarus for native
four-state logic. With extended electrical settings, Zams rejects logic outputs with
explicit `rz` or `r_off` and inputs with `x_policy: "x"` unless the top
module provides the corresponding DPI adapter.

For adapted designs, drive the ordinary pin with the value bit and use
`assign zams_dpi::drive_bval = ...` for the output mask in map order, with
the first mapped bit at bit zero. A set mask bit means Z for a zero value
and X for a one value. For inputs, use
`assign zams_dpi::sense_four_state = ...` to opt in and read
`zams_dpi::sense_bval` alongside the pins. Zams checks for these continuous
assignments in the preprocessed top. The design supplies the mask values.

## Runner protocol and backend parity

All peers use [ZAMS_COSIM_RUNNER_V4](contract.md#runner_v4-wire-protocol).
Both peers verify the layout digest before Sense. Multiple decks require a
v0.24-compatible runner with capability `0x10`.

The default stdio transport is `--wire-format hex`. Use `--wire-format binary-batch`
with Celox or a compatible `cmd` runner. The host forwards the option
to the runner. Both formats use the same layout handshake and checkpoints.

With the default `zams-cli` features, Rust applications can implement
`InProcDigitalHost` and exchange V4 frames through
[`InProcBridge`](../crates/zams-cli/src/cosim/inproc.rs). Call
`run_tick` when the next input depends on the reply. Use `run_batch` only
when every input is known in advance. The Celox CLI backend still uses stdio.

Stdio runners get 300 s for startup and port discovery. During simulation,
complete frames, DUT output and forwarded stderr renew the 300 s idle budget.
Protocol probes, writes and final EOF have 5 s deadlines.

| Backend | Four-state logic (`0/1/X/Z`) | `wreal`/real | Norton contributions |
| --- | --- | --- | --- |
| Xezim | SV logic | SV real or packed binary64 | Portable by default and with VPI, optional native nettypes with SV sync |
| Icarus VPI | VPI logic vectors | Binary64 words | Portable lowering |
| Celox | V4 logic vectors | SV real or packed binary64 | V4 conductance and current pair, or one direct scalar SV driver |
| Veryl on Celox | V4 wide logic vectors | Packed 64-bit carriers | V4 pair of packed 64-bit carriers |

For Celox, a scalar `io_udn` entry with `"port":"pad"` binds the
voltage input `pad` and the conductance and current outputs `pad__g` and
`pad__j`. Use a packed binary64 word for each Veryl port. To choose the output
names explicitly, use the following map.

```json
{"io_udn":[{"node":"pad","port":"pad","g_port":"pad_g","j_port":"pad_j"}]}
```

For a driver with no voltage input, omit `port` or use the shorthand
`{"node":"pad","port":"pad_g,pad_j"}`. The equivalent split-port mapping
for a bidirectional pad is `io_real` with `v_in`, `g_out` and `j_out`.

For a single SV source with a literal ANSI top, the Celox adapter also
accepts `inout norton_net pad` with one direct `assign pad = norton_thv(...)`
or `norton_isrc(...)` and voltage reads through `pad.V`. It also exposes
direct empty ANSI analog stubs such as `u_rc.vin` through `acmi`. Use scalar
logic ports and named connections to simple signals, and map every connected
stub pin. For nested stubs or multiple drivers, use Xezim or Icarus.

The [parity test](../crates/zams-cli/tests/v013_cross_backend_parity.rs)
compares events, XWF2 and scoped FST bytes across backends.

For native SV real inputs, the first analog sample wakes `always @(vin)`
and `always @*` at time zero even when `vin` starts at 0 V. Later samples
follow the receiver's configured thresholds.

For a runner, bind a real port with `sample:real` or `sample:wreal` and a
resolved contribution with `g,i:norton_net`. For example,
`--runner-d2a "bus:4 echo:real g,i:norton_net"` groups the output pins in
wire order. The pair carries conductance in siemens followed by injected
current in amperes. The host supplies the sensed voltage separately.

With `--split`, Drive appends two snapshots of the logic outputs in
binding order, one before input delivery and one after combinational
settling before clock commit. ADC strobe and code bind as logic outputs.
Use `--standalone` for interactive runner debugging.

## Supply-aware EEnet pads

Use a direct continuous assignment.

```systemverilog
import zams_norton_pkg::*;
module driver(input logic en, inout EEnet pad);
  assign pad = ee_supply(en, 1.0, 10.0, 1.0e-12);
endmodule
```

Bind `pad` with `acmi` or `io_udn`. The bidirectional ConnectModule infers
physical `vdd` and `vss` from the instance and island. Set `domain` if ambiguous.

`ee_supply(en, alpha, R, C)` connects the pad to live rails with conductances
α/R to VDD and (1−α)/R to VSS for 0 ≤ α ≤ 1. Intermediate fractions draw
divider current even without a load.
`ee_abs(en, V, R, C)` injects V/R with conductance 1/R to global ground (0), even on split supplies.
Enabled drivers require R > 0. MNA solves loading and rail currents together.
The host supplies `pad.V`. Contributions sum in canonical order per coordinate.

C is a nonnegative literal in farads, summed even for disabled drivers.
Hi-Z preserves charge. Varying C fails with `COSIM-EE-CAP`.
Zams checks `pad.V` reads and same-node logic or real receivers for exact
two-cycles (`COSIM-OSC`). It skips only receivers proven unused or feeding
only simple `assign` chains that never reach a pad driver.

Procedural writes, delayed assignments, foreign nettypes, child inout drives,
`.*` and hierarchical pad references fail with `COSIM-SV-UNSUPPORTED`.
Zams also rejects force, alias, tran and bind, even in `--define` values.
Recursive includes need readable, quoted paths even in conditional code.
Celox accepts one direct scalar driver per pad. Put voltage reads on a
separate wire.

## SystemVerilog electrical nets with Xezim

Use `zams_norton_pkg::norton_net` for pads without fixed C. Each enabled
Thevenin driver requires R > 0. Pass enable directly to `norton_thv` or
`norton_isrc`. The host supplies the voltage. See the [divider](#do-this-first).

With Xezim 0.12.0, Zams defaults to portable lowering for `io_udn` pads
of type `norton_net` or `EEnet`. This also applies to pads inferred by
`acmi`. Zams converts direct driver assignments and supported field reads
to packed signals. If a construct cannot be lowered, the run stops.

For native nettypes, set `"portable_udn": false` under `structure` and use
`--sync sv`. This supports constructs such as a conditional expression
that selects between two Norton drivers. Zams checks native resolution
in a separate simulation before running the DUT. With this setting,
`--sync auto` uses SV unless the tick is 1 fs. Xezim always uses portable
lowering with VPI because native nets can read as zero. For native unpacked
`norton_net` inout arrays, Zams resolves each element locally and passes
in the host voltage bits to avoid NaNs in the child module.

## Choose an execution engine

Use `--digital-engine interp|jit|auto` with Celox or a compatible
`cmd` wrapper. Celox defaults to `--engine auto`. Zams forwards
`--engine E` only when you specify `--digital-engine E`, including during
port discovery. Icarus, Xezim and Verilator reject the option.

| Runner | Linux x86_64 | Linux aarch64 | Windows x86_64 |
| --- | --- | --- | --- |
| Celox | Native JIT | Native JIT | Native JIT |

`interp` forces interpretation. `jit` requires compilation and fails if
unavailable. `auto` selects JIT on the supported targets above and
interpretation elsewhere.
If Celox cannot build the native simulator in `auto` mode, it reports the
error on stderr and retries with the interpreter. You can switch engines
when restoring a checkpoint. The design identity, wire format and replay
checks stay the same.

## Combine SPICE, Veryl and SystemVerilog

Use `--veryl` with `--sv`, `-f` or both. Zams selects Celox automatically and
elaborates one digital hierarchy. The top can be in either language. For
example, an SV wrapper can instantiate a Veryl core and connect its outputs
to the SPICE deck through the pin map.

```sh
zams cosim --netlist plant.sp --top Controller --connect pins.json \
  --veryl core.veryl --sv wrapper.sv --digital-engine auto

zams mc --analysis cosim --runs 10 --netlist plant.sp --top Controller \
  --connect pins.json --veryl core.veryl -f rtl.f --probe 'v(out)'
```

In a Veryl top, instantiate an SV module with `inst child: $sv::Child(...);`.
Named inputs accept Veryl expressions, including concatenations and literals.
For example, `a: {hi, lo}, b: 8'h0f` connects two pins. Operators and fill
literals use the SV input width as a minimum. If the width depends on an
unresolved parameter or type, assign the expression to a Veryl signal of
the intended width and connect that signal. Use `y: _` for an open output.
In an SV top, use the bare module name for a loose `.veryl` file. For a
Veryl project, use its emitted module name, usually `project_Module`.
Celox honors the manifest's prefix settings and rejects external dependencies.
Only top-level ports appear in the inferred pin map.

Both commands accept `-f` for SV-only and mixed designs. Paths are relative
to the filelist that contains them. Zams expands nested lists in place,
then appends the explicit `--sv` file. For a custom mixed runner use
`--digital-backend cmd --digital-bin PATH` with a source-only filelist. It
receives `--lang mixed`, one `--sv-source PATH` per SV file, then the Veryl
path.

For SystemVerilog, `zams cosim` applies filelist definitions before
command-line definitions. The last definition of each case-sensitive name
wins. For example, `-D CODE=5` overrides `+define+CODE=2` in the filelist
during both port discovery and compilation.

## Preprocess SystemVerilog with Celox

For SV-only and mixed designs, Celox expands the SV files as one ordered
compilation unit. A `` `define `` in a header or an earlier source remains
visible to later files until it is undefined. The same options apply during
port discovery and simulation.

```sh
zams cosim --netlist plant.sp --top Controller --connect pins.json \
  --digital-backend celox -f rtl.f -I shared -D WIDTH=8 --define ENABLE
```

Both `zams cosim` and `celox-cosim` accept repeated `-I DIR` (`--include-dir`)
and `-D NAME[=VALUE]` (`--define`). A bare name expands to `1`. For example,
`rtl.f` can contain the following lines.

```text
+incdir+inc+vendor/include
+define+SYNTHESIS+DEPTH=16
types.sv
controller.sv
```

Celox searches beside the including file first, then in filelist directories
and finally in command-line directories, in order. Filelist definitions
precede direct definitions. For `zams mc --analysis cosim`, put these
options in the filelist. Veryl-only designs reject SV options.

The standalone runner binds the expanded SV, observed header contents,
ordered definitions and include paths to the checkpoint. Paths can affect
`` `__FILE__ `` and line directives. Keep them stable when restoring a
preprocessed design. Designs without directives, macro uses or preprocessing
options retain their original checkpoint identities.

## Derived clocks and restore

Celox starts digital input history at `X`. Under the IEEE 1800
four-state edge rules, the first drive to `0` is a falling edge and the
first drive to `1` is a rising edge. A transition from `Z` to a known
level follows the same rule. A change from `0` to `X` or `Z` is rising,
and from `1` to `X` or `Z` is falling. Moving between `X` and `Z` or holding
a level produces neither edge. This applies to clocks and asynchronous
resets on the first sample and subsequent deliveries.

An active edge into X or Z wakes each block sensitive to that reset.
The reset condition is unknown, so the block runs its data arm. Celox
dispatches the reset event across all its clock domains and preserves
the sampled X or Z.

Celox delivers coincident top-level edges together. It can also run internal
clocks that its event plans derive from these edges, such as a register
divider. Drive asynchronous resets through scalar top-level inputs. An
internal clock outside those plans fails at load time. If changing data
alone moves a derived clock, the runner stops before the next DRIVE. For
example, change the enable of `clk & enable` while `clk` is low. Changing
it while `clk` is high can produce an edge that a data write cannot deliver.

To exercise a Veryl top, SV middle and Veryl leaf from the repository root,
run the following with `celox-cosim` on your path.

```sh
cd tools/zams-cosim-celox/tests/hdl
printf 'step\nstep tick=1 clear_n=1\nsave_state\n' | \
  celox-cosim --standalone --lang mixed -s Outer -f hierarchy.f -D INVERT=0 \
  hierarchy.veryl pll/rtl/divider.veryl
```

Send `restore_state HEX` with the returned image to a fresh invocation
using the same design. Replay restores the divider phase and held clock
level. The next rising edge toggles `divided`.

## Install prebuilt companion runners

Choose the CLI and companion archive for the same tag and platform from
[Zams releases](https://github.com/ds54e/zams/releases). Replace `$tag`
with the full tag, including the leading `v`.

| Platform | Companion archive |
| --- | --- |
| Linux x86_64 | `zams-cosim-runners-$tag-linux-x86_64.tar.gz` |
| Linux aarch64 | `zams-cosim-runners-$tag-linux-aarch64.tar.gz` |
| Windows x86_64 | `zams-cosim-runners-$tag-windows-x86_64.zip` |

Verify both downloads against the release's `SHA256SUMS` before extracting
them. Place `zams-celox-cosim` beside `zams` (both have the `.exe`
suffix on Windows). Zams discovers the runner there
automatically. On Linux, place the bundled `zams-xezim` there too and
check its version with `zams-xezim -V`. The companion archive includes
licenses and third-party notices. Install external simulators such as
Verilator separately.

To install companion runners in GitHub Actions, set `cosim-runners`.

```yaml
- uses: ds54e/zams/.github/actions/setup-zams@v0.82.0
  with:
    version: v0.82.0
    cosim-runners: 'true'
```

The action defaults to CLI only. With companions it checks both SHA-256
digests, the Celox runner protocol and `zams-xezim -V` when bundled on Linux.
Use `sha256` to pin the CLI archive. For tags without companions, build
the runners from source.

The [release workflow](../.github/workflows/release.yml) builds the Zams workspace
with Rust 1.100.0. The standalone Celox `0.19.0` runner uses Rust 1.100.1
and Veryl `0.23.0` metadata. See the [dependency notices](../THIRD_PARTY_NOTICES.md#optional-co-simulation-runners)
for the pinned crates.

## Build from source

The Celox runner has its own Cargo workspace and builds the shared
[runner core](../tools/zams-cosim-runner-core/README.md). On Linux, use
rustup and a C toolchain. Build from the repository root with a shared
output directory so Zams finds the runners beside it.

```sh
rustup toolchain install 1.100.0 1.100.1 --profile minimal
export CARGO_TARGET_DIR="$PWD/target"
cargo +1.100.0 fetch --locked
cargo +1.100.1 fetch --locked --manifest-path tools/zams-cosim-celox/Cargo.toml

cargo +1.100.0 build --offline --locked -p zams-cli --bin zams
cargo +1.100.1 build --offline --locked --manifest-path tools/zams-cosim-celox/Cargo.toml
```

Celox pins Rust 1.100.1. When building from the repository root, specify
`+1.100.1` because rustup selects the toolchain before Cargo reads
the manifest path. If you install the binaries separately, put the runners
on `PATH` or select one with `--digital-bin PATH`.

## Check a closed-loop SAR conversion

Install Icarus Verilog (`iverilog` and `vvp`) for the reference run. From
the same shell, enable Celox in the [SAR integration test](../crates/zams-cli/tests/cosim.rs).

```sh
ZAMS_REQUIRE_CELOX=1 \
  cargo +1.100.0 test --offline --locked -p zams-cli --test cosim \
  real_runner_sar_parity_and_cross_backend_restore -- --exact
```

The comparator feeds each decision back to the controller. The final
three-bit code must be `101`. In both event and sampled modes the test
compares event logs, XWF2 waveforms and checkpoints byte for byte. Each
controller also resumes the other controllers' checkpoints at 20 ps.

## Verify three closed-loop AMS macros

[Compare SAR ADC, PLL and LDO runs](../crates/zams-cli/tests/real_ams/README.md)
across Icarus Verilog and Verilator.

## Recordings and restore

Default event-mode output is `cosim.zwf` and `cosim.events`. Set `--wave-out FILE` and `--event-log FILE` to rename them. Successful runs atomically replace matching recordings unless `--no-clobber` is set. `--no-wave` suppresses recording and conflicts with recording options, `--min-pulse-ps` and `--save-at`. Keep the event log for [VCD or FST export](integrations.md#gtkwave-and-surfer).

At an instantaneous change on an exchange, the default adaptive grid records two rows at the same time. The first holds the values just before the change and the second holds the settled values. This preserves the crossing time in `wave find` and `wave meas` even when only a digital pin changes. The uniform grid samples the settled side at grid points.

At time zero, `.meas tran` starts driven components at their settled
values. In independent components it also sees the initial bias before
a source step or the release of an `.ic` clamp. A crossing at zero
therefore counts toward `CROSS`, `RISE` or `FALL`.

For memoryless analog circuits with nonlinear sources, `FIND AT` evaluates
the circuit at the requested time. `MIN`, `MAX` and `PP` also sample the
`.tran` print grid between solver steps. When the interpolated signal
turns between samples, Zams evaluates the circuit at the estimated
turning time. These extra samples are used only for measurements.
A peak narrower than the print interval can still fall between samples.

Use `.save v(c)` or `.print tran v(q,c)` in an analog deck to add voltages to the map's `observe.probes`. Each deck selects nodes on its own island. Recordings require explicit voltage probes. Wildcards, branch currents and device vectors are unsupported. For a deck shared with `sim`, disable automatic current recording with `.option savecurrents=off` before running `cosim`.

Use `.four 2g v(c)` to measure the final 2 GHz period on the committed coupled trajectory. The harmonic table and THD appear on stderr and in `runs[].four` with `--json`, even with `--no-wave`. Scalar-only sweeps, checkpoints and incremental replay do not support `.four`.

Explicit `--save-state FILE --save-at TIME` checkpoints are create-only. Use `--restart FILE` with unchanged deck, pin map, view configuration, tick, mode and grid. [CKP5 replay](cosim-checks.md#checkpoint-probes) also checks the HDL project, backend and input bindings. SV replay stops on a drive mismatch.

## Reuse a coupled boundary

Run twice with `--incremental --incremental-dir ./cache --verify-cold`. The default directory is `.zams/cosim`. One checkpoint per key records the first sealed exchange at or after half the stop time or `--prefix-time SEC` on the tick grid inside the run. A quiet design can reach the end first.

On a hit, the digital peer replays from zero while the analog side resumes at the cut. Even a late edit to the deck, controller, map or solver settings can invalidate reuse. A damaged image or divergent replay triggers a fresh run. Inspect `cache_hit`, `exchanges_replay` and `verify_cold_0_ulp` on stderr. Cold verification compares trajectories, recordings and scalars. Do not combine incremental mode with `--sweep`, `--save-at` or `--restart`.

## Verilog-AMS connectrules and cycle checks

With [OpenVAF installed](pdk.md#base-toolchain), run `zams pdk compile pad.vams --top top` in [the examples directory](../crates/zams-cli/examples/pad.vams). Inspect `ams.toml` beside the printed OSDI path. The first connectrules block selects a logic-to-electrical boundary at `top.pad` with 25 Ω drive. The first matching rule wins. JSON pin rules are separate. Recursive instantiation reachable from the top produces `VAMS-ELAB009`. Break the cycle at the named instance.
