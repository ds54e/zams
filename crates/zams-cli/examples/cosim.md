# Closed-loop analog simulation with SystemVerilog or Veryl

Run the three-bit SAR fixture from the workspace root. Its SV controller drives a
weighted DAC, samples a comparator with a 2 ps pole and prints `SAR code 101`.

```sh
zams cosim --netlist crates/zams-cli/tests/cosim/sar.cir \
  --sv crates/zams-cli/tests/cosim/sar.sv --top sar \
  --connect crates/zams-cli/tests/cosim/map.json
```

Icarus, Xezim and Verilator search the directory containing the `--sv` file for included
headers during port validation and compilation. Add more directories with
`--sv-include DIR` or `-I DIR`, for example `-I rtl/common -I vendor/headers`.
Relative paths use the caller's working directory. The source directory comes
before these additional directories, which follow command-line order.

For multiple SV sources, use `-f project.f` in place of `--sv`. If you supply
both, the `--sv` source follows the list. For example, a project file can contain

```text
# Paths are relative to the file that lists them.
+incdir+include+vendor/headers
+define+BITS=3
rtl/pkg.sv
-f rtl/blocks.f
"rtl/top level.sv" // controller
```

Nested lists expand in place. Use double quotes for spaces and start comments
with `#` or `//` at a word boundary. Icarus, Xezim and Verilator accept `-I` and `-D`
as well as the plus forms above. Source directories come first in list order,
then filelist include paths and command-line include paths. Defines apply to
all sources. The `cmd` backend accepts source paths only.

Connect maps accept an optional top-level `"schema_version": 1` or `"schema_version": 2` (v2 adds `"auto_connect": true` to match equal SPICE/RTL port names automatically while giving explicit bindings priority; see [`docs/cosim.md`](../../../docs/cosim.md)). Omitting it defaults to schema version 1. Any other version or type is an error.

The analog deck can use SPICE or Spectre syntax. Its transient analysis supplies
the stop time as a whole number of boundary ticks. The generated SystemVerilog harness
instantiates the module named by `--top` and connects its ordinary named ports.
Give timing-dependent SV source an explicit timescale. Select the exchange
quantum with `--tick 1ps|100fs|10fs|1fs`. The default is 1 ps. Map fields ending
in `_ps`, the save target and the minimum pulse width are in picoseconds at
every resolution. XWF2 records time in seconds.

For a 1 fs quantum, pass `--tick 1fs --sync auto` or `--tick 1fs --sync vpi`
with Icarus or Xezim on Unix. The stop must be strictly below 2⁵¹ fs in
both event and sampled modes to guarantee distinct XWF2 tick timestamps.
The default `--sync sv` and any `auto` selection that would use SV reject 1 fs.

## SV tops and Verilator DPI

Add `--sv-backend verilator` to the SAR command to build a live DPI peer
with Verilator, make and a C++ compiler. Use `--sv-bin PATH` to select
the Verilator executable. In event mode, a timed drive can interrupt the
analog deadline. The harness settles the DUT after applying the senses
and samples the outputs in the same time slot. Sampled mode advances to
the next sample even if the DUT changes in between. Use two-state logic
and real or packed binary64 ports. VPI and `norton_net` are unsupported on this path.

A SystemVerilog design can own the hierarchy. Instantiate an empty ANSI
module for an analog cell and bind its ports relative to `--top`. For
example, in `module top` with `rc u_rc(.vin(cmd), .vout(sense))`, use
`module rc(input vin, output vout); endmodule` and this map.

```json
{"acmi":[{"port":"u_rc.vin","node":"in"},{"port":"u_rc.vout","node":"out"}]}
```

The stub input drives the SPICE node and its output receives the analog
result. [The two-island example](../tests/cosim/sv_top.rs) also shows
nested instances, real ports and feedback.

## Choosing a digital backend

Use `--digital-backend auto|xezim|icarus|veryl|celox|cmd` (or `--backend`). SystemVerilog
(`--sv` or `-f`) defaults to `auto`, which selects Xezim first (bundled as `zams-xezim` on Linux) and falls back to Icarus when Xezim is absent, and also supports Celox and
command wrappers. Veryl (`--veryl`) defaults to the external Veryl runner
and also supports Celox and command wrappers.

Set `--digital-bin PATH` to override `ZAMS_DIGITAL_BIN`. For the Veryl
backend, `ZAMS_VERYL_RUNNER` is a fallback. Otherwise the CLI looks for
`iverilog`, `xezim`, `veryl-cosim` or `celox-cosim` beside `zams` and then
on `PATH`. Supply an executable explicitly for `cmd`. Keep legacy options
separate from the new flags.

```sh
zams cosim --netlist plant.sp --connect pins.json --top controller \
  --veryl controller.veryl --digital-bin /path/to/veryl-cosim
```

External controllers implement `--emit-ports --top MODULE` for ACMI and
`-s MODULE --event --stop TICK` for the OPEN/DRIVE protocol. Celox receives
`--lang sv` or `--lang veryl` before the source paths. A Veryl `cmd` peer
receives `--lang veryl`. An SV `cmd` wrapper receives the existing
`-s zams_cosim_harness SOURCES... cosim.sv` argument list.

`--veryl` also accepts a project directory or `Veryl.toml`. When a deck
selects a Veryl adapter through `view="veryl"`, omit the HDL source to
use its resolved project. Supply `--top` to identify the controller module.
The usual adapter pin checks and project input hashes still apply. Bind
each input, including clocks and resets, through `a2d` and each driven
output through `d2a`, or use `acmi` to infer directions. Bus nodes are
LSB first. The runner accepts two-state logic and split IO.

For cross-backend checkpoints, use the same deck, view configuration,
connect map, tick, mode and recording grid with `--sync sv`. The restoring
peer replays the journal through the saved exchange. A controller that
produces a different drive before the cut fails with `COSIM-RESTORE-DIVERGED`.
The [parity regression](../tests/cosim.rs) builds its Veryl and Celox test
peer offline with rustc.

## Scalar corner sweeps

Add `--sweep` to run a deck's `.step` values or Spectre `sweep paramset` rows.
For example, given a map with `dac` and `load` islands, this command writes a
CSV table to stdout.

```sh
zams cosim --sweep --sv controller.sv --top controller --connect islands.json \
  --probe 'v(dac.out),v(load.out)' --format csv
```

The sweep takes the Cartesian product across islands. The unnamed netlist,
if present, varies fastest, followed by named islands in alphabetical order.
Parameters in one paramset row vary together. Each row contains the qualified
corner coordinates, zero-based `point`, final probes, transient measurements,
optional ADC metrics, and the trajectory and event hashes. Each point uses the
same seeds as a standalone run. Icarus and Xezim compile the harness once and
start a fresh simulation at each point, including points with different stop times.

Use `--format json` for an object with `schema_version` set to 1, `columns` and `rows`. Unresolved measurements
produce empty CSV fields or JSON nulls. The table is published after every
point succeeds. Recording and checkpoint options apply to single-point runs.

## Parallel Monte Carlo trials

From the workspace root, sample the SAR input and report each die's final comparator state.

```sh
zams mc --analysis cosim --runs 256 --threads 20 \
  --netlist crates/zams-cli/tests/cosim/sar.cir \
  --sv crates/zams-cli/tests/cosim/sar.sv --top sar \
  --connect crates/zams-cli/tests/cosim/map.json \
  --source Vin --mean 0.5 --sigma 0.1 --seed 42 --probe 'd(cmp)' --format json
```

Icarus and Xezim reuse the compiled harness across trials and corners. Each
peer reads relative DUT files from the caller’s working directory and has
private temporary, coverage and cache paths. Each trial builds its sampled
analog deck and streams its measurements. Output follows sweep-point and run order. Each row contains the
selected probes, transient measurements, and 16-digit hexadecimal
`committed_trajectory_hash` and `event_log_hash` strings.

`--param-seed` selects the parameter draws and defaults to `--seed` when
supplied. Transient noise uses the independent `--noise-seed` or deck noise
seed. Run zero preserves the full base noise seed. For base seed `b`, run `i` uses
`b ^ mix(b) ^ mix(b + i * 0x9e3779b97f4a7c15)` with wrapping 64-bit arithmetic,
where `mix` is the SplitMix64 finalizer. Transient MC uses the same rule. Named
islands then derive their own streams.
Standalone cosim uses trial zero's SPICE and Spectre parameter draws.

An unmet measurement produces an `unresolved` row. A DUT `$fatal` or a
failed boundary exchange produces a `failed` row with empty CSV fields or
JSON nulls. Map, probe, measurement-schema and SV preparation errors abort
the batch before it publishes a table.

## Delivered supply energy

Use `.meas tran work integ p(vdd, vss, Vsrc)` for joules and
`.meas tran watts avg p(vdd, vss, Vsrc)` for watts. Both accept `from`
and `to` in seconds. Omitting the reference, as in `p(vdd,Vsrc)`, uses
ground. The branch must have a measurable MNA current, for example a voltage
source. With the source positive terminal on the supply, delivered energy is
positive and returned energy is negative.

To report all three rail scalars during cosim, a sweep, or waveform-less MC,
add a rail to the connect map.

```json
{"power_rails":[{"name":"core","node":"vdd","ref_node":"vss","branch":"Vsrc"}]}
```

This emits `rail_core_charge_c` = −∫i dt, `rail_core_energy_j` =
−∫(Vdd − Vss)i dt, and `rail_core_avg_power_w` = energy / duration over the
transient. The optional `ref_node` defaults to ground. In multi-island maps,
set `island` to select a deck. Use its local node and branch names. Its output
columns carry the same island prefix as deck measurements.

The integrator evaluates differential voltage and branch current at three
Gauss–Legendre points on each committed, window-clipped span. This integrates
their quartic product exactly up to floating-point rounding. Instantaneous
settling contributes zero area. A checkpoint preserves the accumulated sums
and durations across a restore.

## Coherent ADC spectrum

Add an `adc_spectrum` object to the connect map for either `zams cosim` or
`zams mc --analysis cosim`. This example measures a tone completing 15 cycles
in 64 conversions. The code bus and active-high conversion strobe
are simple signal names on the SV top. They can also serve as mapped pins.

```json
{
  "adc_spectrum": {
    "code": "code", "strobe": "ready", "samples": 64, "bin": 15, "harmonics": 5
  }
}
```

Initialize the strobe low. The first observed low-to-high transition starts
the aperture, and each rising edge captures the settled code after the last
same-tick NBA. Use a 1–53 bit unsigned or offset-binary code by default, or
specify `"signed":true` to decode two’s-complement at the captured bus width. The sampler
rejects X/Z on the strobe during acquisition and on the code at a sampling edge.
Edges must be equally spaced in boundary ticks. ADC spectra require event
mode so each strobe transition wakes the peer.

`samples` must be a power of two from 8 through 1048576. Arrange the input
tone to complete exactly `bin` cycles in that many sample periods, with
`0 < bin < samples/2`. The bin must be odd to visit every sample phase. The sink retains
the first complete aperture in memory. The default OSR is 1 with a rectangular window.
Later conversions fall outside the measurement. An incomplete or invalid
aperture fails the trial. Waveform-less MC uses constant disk space per scalar
row regardless of aperture length or simulated time.

For an oversampled converter, set the integer `osr` to its oversampling
ratio. The signal band includes bins 1 through floor(samples / (2 × osr)).
An OSR above 1 selects a periodic Hann window automatically. An explicit
`"window":"rectangular"` requires OSR 1. Use `"window":"hann"` at any OSR
to remove the sample mean, apply the periodic Hann, and sum signal power
in bins [bin−1, bin, bin+1]. All three must fit inside the signal band
above DC and below Nyquist. Noise and distortion use the remaining in-band
bins. Hann SFDR uses the strongest contiguous residual lobe of up to three
bins. THD includes each retained folded harmonic and both neighboring bins.
All three bins must lie inside the signal band, strictly between DC and Nyquist,
and outside the fundamental's three bins.

| Output | Definition |
| --- | --- |
| `adc_sinad_db` | 10 log₁₀ of fundamental power divided by all other in-band non-DC power |
| `adc_enob` | (SINAD in dB − 1.76) / 6.02, referenced to a full-scale sine |
| `adc_sfdr_dbc` | 10 log₁₀ of fundamental power divided by the strongest in-band spur power |
| `adc_thd_dbc` | 10 log₁₀ of combined harmonic power divided by fundamental power |

`harmonics` selects the highest harmonic order (2–1024, default 5).
Harmonic bins fold around Nyquist. Each distinct folded bin contributes once,
excluding DC and the fundamental. Interior bins include their negative-frequency
partners and Nyquist contributes once. A ratio with zero power in its numerator
or denominator is reported as unresolved.

For the SKY130 SAR bus, pack `d10` through `d0` into an unsigned 11-bit
SV signal `d`, with `d0` as the least significant bit. For a coherent
256-conversion record at bin 31, use the following map and drive the input
at 31/256 of the conversion rate. The resulting `adc_sinad_db` is the SNDR
used by the SAR collector. Harmonics 2 through 5 occupy bins 62, 93, 124 and 101.

```json
{"adc_spectrum":{"code":"d","strobe":"dv","samples":256,"bin":31}}
```

### ADC energy and figures of merit

Combining `power_rails` and `adc_spectrum` sums delivered energy across the
declared rails. The window opens at the first conversion strobe t₀.
The second strobe establishes the conversion period T. For N codes the
energy window is [t₀, t₀ + NT), including the full last period. The reported
figures use the following definitions, with E in joules and BW = 1/(2T × OSR).

| Output | Definition |
| --- | --- |
| `adc_fom_walden_j` | E / (N × 2ᴱᴺᴼᴮ) |
| `adc_fom_walden_2bw_j` | OSR × E / (N × 2ᴱᴺᴼᴮ) |
| `adc_fom_schreier_db` | SINAD + 10 log₁₀(BW / average aperture power in watts) |

An early stop in the last period leaves the spectrum available and the FoMs
unresolved. With FoM enabled, a stop after the period is known but before
all N codes arrive leaves both the spectrum and FoMs unresolved. The FoMs
require positive net energy and resolved spectral inputs.

## Setup and hold timing

```json
{"timing_checks":[{"name":"rx","data":"data","clock":"pilot","setup_ps":1,"hold_ps":0.3}]}
```

Use mapped logic bit names for data and clock. The clock defaults to rising
edges and data to both edges. Set `clock_edge` or `data_edge` to `rising`,
`falling` or `both`. Both time requirements default to zero.

Each check reports the minimum signed setup and hold slack in seconds, for
example `timing_rx_physical_setup_slack_s` and `timing_rx_wire_hold_slack_s`.
Setup uses the preceding data edge and hold the following one. Coincident
edges have zero separation in both checks. An unobserved pair is unresolved.
Physical edges use the mapped differential or live-rail threshold on each
committed analog span. Wire edges use consecutive known levels in the delivered
A2D replies or settled D2A frames. A sampled reply can coalesce multiple
analog crossings into one transition. A split pad's output enable controls
its driver and has no separate analog node. Checks involving `oe` report
wire slack and leave both physical margins unresolved.

## Clock jitter

Add a `jitter` object to the connect map for `cosim`, `cosim --sweep`, or
`mc --analysis cosim`. For example, this measures rising crossings of 0.54 V
on the PLL feedback node after the first 2 ns.

```json
{"jitter":{"node":"ring.y","threshold_v":0.54,"edge":"rising","period_ps":420,"start_ps":2000}}
```

`node` and the positive reference period `period_ps` are required. Set
`ref_node` for a same-island differential voltage. The defaults are ground,
a 0 V threshold, rising edges, and the entire transient. `edge` also accepts
`falling`. Both `start_ps` and `stop_ps` are inclusive. The meter follows
quadratic crossings within committed steps and instantaneous changes at seals.
A threshold touch counts only when the signal emerges on the other side.

For edges at times `t[k]`, let `T[k] = t[k] - t[k-1]` and `P` be the
reference period. The meter reports RMS and population standard deviation in
seconds for period error `T[k] - P`, cycle-to-cycle difference
`T[k] - T[k-1]`, and TIE `t[k] - t[0] - k*P`. Each uses its own sample
count, including the initial zero for TIE.

Each metric includes its measured `sigma_s` and matched noiseless
`sigma_floor_s`. A noisy trial runs the same sampled decks, peer, noise-cell
timing, and acquisition window with zero noise gain. A trial already running
without noise supplies its own floor. The floor includes deterministic clock
motion as well as numerical variation. The reported `sigma_excess_s` is the
quadrature difference when excess variance exceeds floor variance.
Otherwise, or with fewer than four edges in either run, `unresolved` is 1
and excess is absent. MC reports an unresolved row and preserves the available
measurements. `jitter_edges` and `jitter_floor_edges` give both counts.

## Independent analog islands

An `islands` object names electrically independent decks. Paths resolve relative
to the map file. For example, run `zams cosim --connect map.json --sv dut.sv
--top dut` with this map.

```json
{
  "islands": {"fast": "fast.sp", "slow": "slow.sp"},
  "d2a": [{"port": "enable", "nodes": ["fast.pad", "slow.pad"]}],
  "a2d": [{"port": "ready", "island": "slow", "node": "out"}],
  "probes": ["fast.out", "slow.out"],
  "sample_ps": 5
}
```

Each island keeps its own solver state, step settings and local node names.
The decks share a transient stop. A deck without a transient card inherits the
step and stop from the first deck with one. An optional additional `--netlist`
owns unqualified nodes. A file already listed in `islands` keeps its map name.

Use `island.node` for pins and probes, or set `island` on a pin entry and
use local node names. Each pin resolves its supply and reference nodes in its
own island. Qualify domain rails when declaring a supply specific to one
island. The shared XWF2 and VCD include columns such as `v(fast.out)` and
`v(slow.out)`. The adaptive grid merges the islands’ accepted step endpoints
and exchange times. The uniform grid samples each island on its own dense
solution at every requested time.

For a named map, `island[NAME].accepted_steps` and
`island[NAME].rollback_count` report each solver's final mesh count and local
rollback counter. `cross_island_rollbacks` counts rollbacks during a settlement
on islands that received no drive edit. A local change can roll back its own
island while another island keeps its speculative steps.

For native OSDI islands above the solver's 32-unknown dense threshold, the
CLI selects a rail-bordered solve. This gives cold runs and checkpoint
continuations the same matrix assembly order even with fresh LU scratch.

### Binding VAMS models to islands

The `vams` array assigns each model to a named deck. Paths resolve relative to
the map. A `typed` entry selects an analog law with `top` and binds its ports
to same-named deck nodes. A `driver` entry selects a flat event-driven module
with `module`. Its `cross` and `above` events update local transition drivers.
The command-line `--top` selects the SV DUT.

For `transition(target, delay, rise, fall)`, a changed target takes effect
after the transport delay. Earlier queued changes still run. If a ramp is
in progress when the new target takes effect, the driver interpolates the
voltage at that instant and scales the remaining duration proportionally to
the remaining fraction of the ramp (preserving constant slope per Verilog-AMS
LRM 2.4 §4.5.8). Repeating the same target leaves the ramp unchanged.

For example, with a 15 ps delay, a 20 ps rise and a 10 ps fall, a request
for 1 V at 10 ps starts a rise from 0 V at 25 ps. A request for 0 V at
20 ps interrupts the rise at 35 ps, when the output is 0.5 V. The output
then falls continuously to 0 V over 5 ps (reaching 0 V at 40 ps) unless
another change intervenes.

```json
{
  "vams": [
    {"island": "filter", "typed": "filter.va", "top": "lowpass"},
    {"island": "detector", "driver": "detect.vams", "module": "threshold"}
  ]
}
```

Run the one-pole example from `crates/zams-cli/examples/cosim-vams` with
`zams cosim --sv pulse.sv --top pulse --connect map.json`. The same map
works with `cosim --sweep` and `mc --analysis cosim`. Checkpoint identity
includes each entry's island, kind, source SHA-256 and module in array order.
`--save-at` requires checkpointable typed laws and rejects piecewise and
`idt` laws before starting the SV peer.

### Inspecting connectivity

Add `--islands` to a cosim invocation to print the structural partition of
each assembled deck. The header gives the component, DC boundary and veto
counts. Each component lists original MNA row indices with available SPICE
names. Each accepted boundary identifies the supply, branch current and signed
voltage relative to ground. Each veto identifies the voltage law, its terminals
and the solver's reasons, such as `TimeDependentSource` or `Probed(Node(…))`.
The unnamed `--netlist` appears as `islands[]`.

The report treats mapped pads and references, map probes, explicit voltage
probes and transient measurement operands as observations. The automatic
`v(vdd)` and `v(vss)` waveform columns alone allow a grounded independent DC
supply to remain a cut. For example, adding `--probe 'v(fast.vdd)'` retains
that supply in the reported component. Simulation and recording proceed as usual.

## Save and restore a Co-Sim run

From `crates/zams-cli/tests/cosim`, these commands save with Icarus and resume
with Xezim. Each run writes a full recording, including rows and transitions
before the checkpoint.

```sh
zams cosim --netlist sar.cir --sv sar.sv --top sar --connect map.json \
  --save-at 19 sar.ckpt --wave-out cold.xwf2 --event-log cold.events
zams cosim --netlist sar.cir --sv sar.sv --top sar --connect map.json \
  --restore sar.ckpt --digital-backend xezim --wave-out resumed.xwf2 --event-log resumed.events
```

`--save-at T FILE` takes a whole-picosecond target and a new file path. The
run continues after saving. The first completed SV exchange at or after T
sets the actual cut, reported on stderr. The image includes the sealed
ZAMSBRCKP1 bridge state, host latches, recording prefixes and the ordered
wire frames and replies from time zero through the cut. One image covers every
island at the same sealed SV time, including each island's adaptive step
history, noise cell and speculative horizon. The configuration digest binds
all decks in deterministic island-name order. Earlier images retain their original solver and seed
settings on restore.

The host header encodes the tick period. The original header denotes 1000 fs,
and a sub-ps header carries an explicit little-endian `tick_fs` word.
Use the same analog inputs, connection map, tick, mode, grid and worker count on
restore. A fresh Icarus, Xezim or `cmd` peer receives the recorded replies
while the host checks its frames byte for byte. A prefix mismatch reports
`COSIM-RESTORE-DIVERGED` before publishing recordings. SV source may change
for a branch whose prefix matches. DUT console output resumes after the cut.

A checkpoint taken during a positive-duration Norton ramp retains the active
conductance and current trajectory. The `mid_norton_ramp_restore` regression
saves at a digital exchange at 6 ps on a 12 ps ramp started at 2 ps. The load
is at 0.6 V at the cut. The controller reverses the ramp at 9 ps. The test
checks every XWF2 byte, the crossing log and both trajectory and event hashes
through the release, across Icarus and Xezim with 1 and 20 solver workers.

## Transient white noise

Both modes accept a SPICE card such as `.trannoise fmax=500meg seed=83 scale=2.5`
or the equivalent flags `--noise-fmax 500meg --noise-seed 83 --noise-scale 2.5`.
Settings specified in both places must agree. The seed defaults to zero and
the current multiplier defaults to one. The solver holds white current draws
on a grid with cell width `1/(2*fmax)`. A drive change settles against the
held current and updates the density at the new bias using the same draw.
An active 1/f source causes an error, including at zero scale.

Checkpoints bind the resolved bandwidth, seed and multiplier. Restoring inside
a cell resumes its saved current through the next cell edge or drive change.
For a named island the solver seed is the SplitMix64 finalizer of
`base_seed XOR fnv1a64(map_name)`, using the UTF-8 name and standard FNV-1a
offset basis. Keep the same map name to replay that stream in isolation.
An unnamed `--netlist` uses the base seed directly.

## Pin map

```json
{
  "vdd": "vdd",
  "vss": "0",
  "sample_ps": 1,
  "probes": ["err", "in"],
  "rhi": 50,
  "rlo": 50,
  "rz": 1000000000,
  "low_ratio": 0.48,
  "high_ratio": 0.52,
  "d2a": [{"port": "trial", "nodes": ["b0", "b1", "b2"]}],
  "a2d": [{"port": "cmp", "node": "cmp"}, {"port": "ready", "node": "vdd"}]
}
```

Each `d2a` entry connects an SV output to analog nodes. Each `a2d` entry
connects analog nodes to an SV input. Use `node` for a scalar or `nodes` for a
packed port, ordered from the least significant bit. Port widths must match.
The CLI checks simple packed ranges such as `[N-1:0]` before launch when
`N` has a decimal integer default in the module header. The generated harness
checks elaborated widths with `$bits`.
Use simple SV identifiers and existing electrical nodes. A map can have many
ports in each direction or use a single direction.

| Field | Default | Meaning |
| --- | --- | --- |
| `vdd`, `vss` | `"vdd"`, `"0"` | Live supply nodes shared by the mapped pins |
| `rhi`, `rlo`, `rz` | 50, 50, 1e9 Ω | Pull-up, pull-down and released resistance |
| `low_ratio`, `high_ratio` | 1/3, 2/3 | Falling and rising thresholds as fractions of the live rail span |
| `sample_ps` | 1 | Uniform waveform period in ps and exchange period in sampled mode |
| `probes` | `[]` | Additional nodes or voltage expressions such as `V(plant.out,ref)` to record |

A 1 connects the pad to VDD through `rhi`. A 0 connects it to VSS through
`rlo`. X enables both branches at nominal strong strength. Z leaves a leakage
path to VSS through `rz`. The analog DC operating point starts with the logic drives
released. Receivers use `VSS + ratio * (VDD - VSS)` at each solve. They retain
their last state between thresholds and start at X if the initial voltage is in
that band.

### Verilog-AMS connectrules and cycle checks

A Verilog-AMS `connectrules` block selects the `connectmodule` to insert
when a net crosses disciplines. The [pad example](pad.vams) connects a
logic output to an electrical pad with a 1 kΩ load. It declares two
possible drive resistances.

```verilog
connectmodule drive(input logic d, output electrical a);
    parameter real vsup=1.8, rout=50, rhi=rout, rlo=rout;
endconnectmodule

connectrules nominal;
    connect drive merged #(.rout(25)) (logic, electrical);
endconnectrules
connectrules alternate;
    connect drive merged #(.rout(40)) (logic, electrical);
endconnectrules
```

With [OpenVAF installed](../../../docs/provenance.md#base-toolchain), run
`zams compile pad.vams --top top` from the examples directory. The command
prints the OSDI path. Check `ams.toml` beside it for a boundary at
`top.pad` with `direction = "l2e"`. The CLI selects the first block in
source order, `nominal`. Its override sets `rout` to 25 Ω and both
dependent defaults, `rhi` and `rlo`, follow it.

In Rust, pass `ElaborateOptions { connectrules: Some("alternate".into()), ..Default::default() }`
to `zams_vams::compile_vams` to select 40 Ω. An unknown block name gives
`VAMS-ELAB010`. The CLI's `--top` selects a module. The JSON `rules`
in a `zams cosim --connect` map configure individual pins separately.

Within the active block, the first matching rule wins. For a one-way
connection, list the source discipline first. A bidirectional bridge
needs an `inout` port of each discipline and accepts either order.
Unmatched boundaries use the built-in bridge for their direction.
Untyped wrapper ports inherit disciplines and bus ranges per instance.

Both `compile_vams` and `compile_typed_vams` check the hierarchy reachable
from the selected top. Direct or indirect recursive instantiation produces
`VAMS-ELAB009` at the instance that closes the cycle, with a path such as
`alpha -> beta -> alpha`. Two branches may reuse the same module. Recursion
in an unreachable module does not trigger this check.

### Supply domains and connect rules

A domain names a pair of live SPICE supply and return nodes. A rule supplies
electrical defaults to any number of pins. The following map drives a core pad
and senses a level-shifted output on a separate supply.

```json
{
  "domains": {
    "core": {"vdd_node":"vcore", "vss_node":"gcore"},
    "io":   {"vdd_node":"vio", "vss_node":"gio"}
  },
  "rhi": 100, "rlo": 80,
  "rules": {
    "output": {"domain":"core", "rhi":75, "trise_ps":12, "tfall_ps":5},
    "input": {"domain":"io", "low_ratio":0.3, "high_ratio":0.7, "min_span_v":0.6}
  },
  "d2a": [{"port":"drive", "node":"a", "rule":"output", "rhi":60, "c_pad_f":1e-14}],
  "a2d": [{"port":"sense", "node":"q", "rule":"input"}]
}
```

Resolution starts with the legacy top-level settings, applies the selected
rule, then applies pin fields. In the example the upper leg uses 60 Ω and the
lower leg uses 80 Ω. `d2a`, `a2d`, and split `io` entries accept `rule` and
`domain`. Selecting a domain replaces both inherited rails. Explicit `vdd` and
`vss` (also spelled `vdd_node` and `vss_node`) override individual rails.
Every supply pair must resolve to distinct electrical nodes. A drive targeting
ground or any declared supply rail fails during setup. This includes both
terminals of a `power_rails` entry on the selected island. A rule overriding
one rail inherits the other rail's island qualifier. Other islands can use
the same local names for independent signals.

| Setting | Units and behavior |
| --- | --- |
| `trise_ps`, `tfall_ps` | Conductance ramp durations for a rising or falling drive. `tr_ps` sets both. An interrupted ramp starts at the instantaneous conductance. Defaults are zero. |
| `x_policy`, `tx_ps`, `tx_x_ps` | `snap` retains the Schmitt state in the band. `x` requests X after a continuous mid-band dwell. `tx_ps` delays a new state, and a positive `tx_x_ps` overrides that dwell for X. Defaults are `snap` and zero delay. |
| `min_span_v` | A ratiometric receiver goes to X immediately when VDD − VSS falls below this many volts and reevaluates on recovery. Zero disables the check. |
| `ref_node`, `vdiff_low`, `vdiff_high` | A differential `a2d` compares the pad minus the live reference against signed thresholds in volts. Both thresholds and a reference are required after inheritance, with low < high. Differential receivers require `min_span_v` of zero. |

To give the map ownership of a physical load, place `c_pad_f`, `pull_up_ohm`,
or `pull_down_ohm` on one pin entry. Capacitance and pull-down resistance
connect to that pin's VSS. Pull-up resistance connects to its VDD. On a packed
port each bit gets its own load. Shared pads accept one map load owner across
all three directions, including SPICE aliases and multiple split participants.
Declare a given physical load once in either the deck or the map.

## Real-number ports

Use `input real` and `output real` on the DUT for scalar real-valued signals.
The generated harness converts each mapped input with `$bitstoreal` and each
mapped output with `$realtobits`. You can mix these with packed `[63:0]` ports
that already carry IEEE-754 bits. The same map works for both forms.

```json
{
  "a2d_real": [{"port":"feedback", "node":"out", "delta_abs":0.001}],
  "d2a_real": [
    {"port":"dac_v", "r_ohm":50, "node":"bias"},
    {"port":"pad_v", "r_port":"pad_r", "node":"pad"},
    {"g_port":"pump_g", "j_port":"pump_j", "node":"ctrl"}
  ]
}
```

```systemverilog
module control(input real feedback, output real dac_v, pad_v, pad_r, output [63:0] pump_g, pump_j);
    wire enable = feedback < 0.6;
    assign dac_v = enable ? 1.2 : 0.0;
    assign pad_v = dac_v;
    assign pad_r = enable ? 50.0 : 0.0;
    assign pump_g = $realtobits(0.0);
    assign pump_j = $realtobits(enable ? 1.0e-6 : 0.0);
endmodule
```

A voltage source can use a fixed resistance in ohms (`r_ohm`) or a second
output (`r_port`). A dynamic pair of zero volts and zero ohms releases
the driver. Otherwise resistance must be positive. A Norton pair specifies
conductance in siemens and injected current in amperes. The optional `return`
on a `d2a_real` or `io_real` drive names its second electrical terminal and
defaults to ground. Both terminals must be distinct nodes on the same island.
For example, `{"port":"dac_v","r_ohm":50,"node":"p","return":"n"}` drives a
50 Ω differential DAC. The source delivers `j - g*(V(p) - V(n))` to `p` and
withdraws the same current from `n`. Conductance must be
nonnegative, and `(0, 0)` releases the driver. All words and derived stamps
must be finite. The driven node must be a non-ground signal node.

Use `io_real` when the DUT both drives and reads a pad. Give the drive
the same fields as a `d2a_real` entry and name a separate real or packed input
with `sense_port`. This map reads the pad relative to `vss`.

```json
{"io_real":[{"node":"pad","g_port":"g","j_port":"j","sense_port":"readback",
             "ref_node":"vss","tr_ps":8,"delta_abs":0.002}]}
```

The separate, undriven receiver reports the loaded pad voltage relative
to `ref_node`, including during contention and release. On an `io_real` pin,
the sense reference defaults to the drive’s `return`. The split pin
names `v_out`, `r_out`, `g_out`, `j_out` and `v_in` are also accepted for
`port`, `r_port`, `g_port`, `j_port` and `sense_port`, respectively.

### Scalar `norton_net` drivers

For a scalar SystemVerilog electrical net, map the top-level port once.
The CLI compiles the backend's `zams_norton_pkg` package before the DUT when
the map contains UDN pins.

```json
{"io_udn":[{"port":"pad","node":"out","delta_abs":0.001}]}
```

```systemverilog
`timescale 1ps/1fs
import zams_norton_pkg::*;
module dac(inout norton_net pad);
    logic en = 1;
    initial #50 en = 0;
    assign pad = norton_thv(en, 1.2, 50.0);
    assign pad = norton_isrc(1, -1e-6);
    always @(pad.V) $display("loaded pad voltage %g", pad.V);
endmodule
```

Use a scalar ANSI `inout norton_net` or a literal `interconnect` in the top
port list. The CLI specializes mapped interconnects in a temporary copy.
Zero enable releases the driver.
Unknown enable, nonfinite active values, nonpositive active resistance
and duplicate host drivers fail the settled exchange.

Native Xezim 0.11.8 and later can select between struct-valued drivers
with `?:`. For example, this switches between a voltage source and a
current sink.

```systemverilog
assign pad = en ? norton_thv(1, 1.2, 50.0) : norton_isrc(1, -1e-6);
```

With portable lowering (`"portable_udn": true` or Icarus), older Xezim
releases or an unknown version, the CLI reports `COSIM-UDN-TERNARY`.
Use two assignments with complementary enables for a binary selector.
Scalar `?:` expressions inside helper arguments remain supported.

```systemverilog
assign pad = norton_thv(en, 1.2, 50.0);
assign pad = norton_isrc(!en, -1e-6);
```

The harness supplies the sole `NORTON_HOST` voltage from the analog solve.
Each enabled Thevenin source adds `1/R` and `V/R` to `pad.G` and `pad.J`.
Positive current injects into the node. The host contributes to neither
sum. The same observer, return, DC and slew options as `io_real` apply.
After the packed real words, each UDN adds a sense word and a pair of
drive words in map order. For this example, probe `r(pad)`, `r(pad__g)`
and `r(pad__j)` for voltage, conductance and current.

For `io_udn` on Icarus, the CLI lowers direct `assign` statements using
`norton_thv` or `norton_isrc` and reads of `.V`, `.G` and `.J` in a temporary copy
of the top module. Use Xezim for native nettype resolution across module
boundaries. Xezim 0.11.8 can still leave native UDNs at zero over VPI.
For native UDNs, `--sync auto` selects SV except at 1 fs, which requires VPI.

### Fixed `norton_net` arrays and a dual-LDO power mux

For an unpacked ANSI port such as `inout norton_net pad[0:1]`, supply one node
per element in ascending order. The other fields apply to every element.

```json
{"io_udn":[{"port":"pad","nodes":["left","right"],"return":"vss","tr_ps":20}]}
```

Use `node` with separate ports `pad[0]` and `pad[1]` for individual DC
biases, returns or observer settings. Map every index exactly once in
ascending order. Array declarations accept one dimension from zero through
a decimal upper bound, or `[0:N-1]` with a fixed decimal size or integer
parameter default. Sizes range from 1 to 256. A single-entry `nodes`
still requires an array. The same rules apply to `interconnect`.
Each element has its own resolver, host and probes such as `r(pad[0])`,
`r(pad[0]__g)` and `r(pad[0]__j)`. The drive probes show targets.
The physical conductance and current slew over `tr_ps`. Xezim 0.11.8
still returns NaNs on child reads of unpacked `norton_net` inout arrays.
The CLI creates a local `norton_net` array in a temporary copy of the top and
passes host voltage bits through generated inputs. This keeps the resolved
voltage visible to the DUT. Keep array declarations literal in the source.

[The mux](dual_ldo/mux.sv) connects both regulators across `out` and
`vss`. B starts turning on at 40 ps. A starts turning off at 100 ps.
Both are high impedance from 180 to 240 ps while the 2 pF decoupling
capacitor discharges. A finite return impedance allows `vss` to move.
The CLI checks conservation across all islands.
`conservation_intervals` counts the subintervals checked. The four maxima
`conservation_r_v`, `_i`, `_q` and `_e` measure voltage, current, charge and
energy residuals in SI units, including the return row.

Run the transistor example from the workspace root with Xezim and
the SG13G2 OSDI bundle. Use `linear.sp` directly for the passive load.

```sh
ex=crates/zams-cli/examples/dual_ldo
sed "s|@MODELS@|$ZAMS_OSDI_DIR/decks/ihp_sg13g2_lv_flat.mod|" "$ex/cmos.sp.in" > mux.sp
run_mux() {
  zams cosim --netlist mux.sp --osdi "$ZAMS_OSDI_DIR/osdi/psp103.osdi" \
    --sv "$ex/mux.sv" --top mux --connect "$ex/mux.json" --digital-backend xezim --digital-bin "$XEZIM_BIN" \
    --wave-grid uniform "$@"
}
run_mux --save-at 80 overlap.ckp
run_mux --restore overlap.ckp --wave resumed.xwf2 --event-log resumed.events
cmp cosim.xwf2 resumed.xwf2
cmp cosim.events resumed.events
cargo test -p zams-cli --test cosim udn::dual_ldo -- --nocapture
```

The tests run independent ngspice-47 decks with PWL switch controls,
compare every 1 ps sample and check byte equality across 1 and 20 workers
and restores during B's turn-on ramp, full overlap and high impedance.

On a `d2a_real` or `io_real` drive, `tr_ps` gives the time in picoseconds
to slew both Norton coefficients linearly to their new targets. It
defaults to zero for an immediate change. A new target during a ramp
starts from the instantaneous conductance and current. An unchanged
target keeps its original end time. Release slews both coefficients to
zero over the same duration. DC initialization takes effect immediately.

To bias a real output before the analog DC operating-point solve, set
`dc_v` in volts. It uses the fixed `r_ohm` unless you supply a positive
`dc_r_ohm`. A voltage initialization for a dynamic resistance requires
`dc_r_ohm`. Alternatively, specify both `dc_g` and `dc_j` in siemens and
amperes. For example, `{"port":"up","node":"up","r_ohm":50,"dc_v":0}` biases
a gate low through 50 Ω during DC. Its first settled SV drive must produce
the same Norton conductance and current or the run fails with
`COSIM-DC-MISMATCH`. Omitting the DC fields starts the port released and
allows any valid first drive. A released gate needs another DC path.

A real receiver publishes its DC voltage and each subsequent voltage that
crosses its deadband. The width is `delta_abs + delta_rel * abs(last_voltage)`,
where `last_voltage` is the most recent DC or deadband publication.
Defaults are 1 mV and zero respectively. At least one tolerance must be
positive. The SV input holds the last publication through each OPEN. An
output-only drive needs no feedback exchange after settling.

A receiver can set `ref_node` to measure pad minus reference in the same
island. The default reference is ground. Use `levels` for a strictly
increasing array of voltage thresholds and `slope` for a signed derivative
threshold in V/s. Both publish the differential voltage at the crossing.
The optional `direction` selects `rise`, `fall`, or `both` (default) for
level crossings. Slope crossings are observed in either direction.
With explicit triggers alone, the receiver publishes its DC value and
trigger crossings. Set `delta_abs` to enable additional deadband events.
Slope observation requires a transient without a noise clock.

The sense reply appends one word per `a2d_real` entry. The postponed drive
frame appends the `d2a_real` words after the logic and optional split-pad
words, in map order. Each direction appends its `io_real` words after its
standalone real words, in `io_real` array order. Paired fields are ordered
voltage then resistance, or conductance then current. A direction with zero logic bits retains its
single `0` placeholder. Each additional word is exactly 16 hex digits
(`%016x`), separated by one space. The event log records the same hex
payload with direction `a2d_real` or `d2a_real`. XWF2 and VCD expose held
boundary values as `r(port)` and physical node voltages as `v(node)`.

## Bidirectional pads

For a split pad, use three scalar SV ports per participant. The two outputs carry its
data and output enable. The input reads the settled voltage of the physical
pad through the same live-rail Schmitt receiver as an `a2d` input. For
example, these two open-drain drivers share one SDA pull-up and capacitance
in the analog deck.

```json
{
  "io": [
    {"node":"sda", "out":"a_data", "oe":"a_enable", "in":"a_read", "drive":"open_drain"},
    {"node":"sda", "out":"b_data", "oe":"b_enable_n", "in":"b_read", "drive":"open_drain", "oe_polarity":"low"}
  ]
}
```

Each participant owns a pair of rail conductances. All driver changes at an
exchange settle together. When one participant releases the node while
another still pulls low, both receivers continue to see the loaded bus.
Each released participant contributes its own finite `rz` to VSS.

| Condition | `push_pull` (default) | `open_drain` |
| --- | --- | --- |
| OE inactive | Release | Release |
| OE active, out = 0 | Pull down through `rlo` | Pull down through `rlo` |
| OE active, out = 1 | Pull up through `rhi` | Release |
| OE active, out = X or Z | Enable both legs | Pull down through `2*rlo` |
| OE unknown, out = 0 | Pull down through `2*rlo` | Pull down through `2*rlo` |
| OE unknown, out = 1 | Pull up through `2*rhi` | Release |
| OE unknown, out = X or Z | Enable both legs at half conductance | Pull down through `2*rlo` |

`oe_polarity` defaults to `"high"`. The unknown-OE rows apply to both X and Z
with the default `x_enable` policy of `"uncertain"`. Set `x_enable` to `"drive"`
to treat unknown OE as active, `"release"` to release, or `"fatal"` to stop at
the first unknown enable. The wave and event log preserve the raw four-state
values of all three ports.

For a scalar ANSI `inout wire pad`, use `{"port":"pad","node":"sda"}` in
`acmi`, `io` or `inout`. Drive it with `assign pad = en ? data : 1'bz;`.
The CLI separates the drive from the receiver in a temporary copy of the
top module. A Z drive releases the pad. Reads of `pad` see the analog
receiver. Keep the declaration and continuous assignments literal in the
top source.

The CLI scans the selected top module before launch. For sources with includes, macros, or
conditional compilation, the Icarus, Xezim and Verilator backends preprocess with the selected
compiler and its harness defines. With `--digital-backend cmd`, pass the source expanded
by your wrapper's compiler and defines to `--sv`.

For split maps, the postponed drive frame includes two extra drive samples taken
just before applying the sense reply and after its combinational updates, before
the next NBA pass.
The host tracks each receiver on a shared node using its own domain thresholds.
After a drive change flips a receiver during settle, the host tracks the
physical duration of consecutive feedback reversals. A gap of at most 1 ps
extends the chain by the elapsed time. At 32 ps it triggers `COSIM-OSC`.
The legacy 1 ps sampled mode retains its check for 32 consecutive full sample
periods. Each reversal requires an immediate drive change that persists
through the postponed sample and a flip back during settle. A gap, an independent
drive change, or a change first seen in a later NBA pass breaks the chain.

The two-master I²C fixture checks arbitration loss, clock stretching, both
release orders and a simultaneous handoff. It compares every receiver edge
to a cold ngspice-47 conductance replay and compares recording bytes at
1 and 20 threads. To include Xezim, put it on PATH or set `XEZIM_BIN`.
Set `ZAMS_REQUIRE_XEZIM=1` on hosts where the Xezim checks must run. A
missing executable then fails the tests. With both variables unset and no
Xezim on PATH, the Icarus and command-backend checks still run.

```sh
cargo test --offline --locked -p zams-cli --test cosim split:: -- --nocapture
```

## Event synchronization

By default, `--mode event` exchanges pins at startup, at digital drive changes,
at predicted receiver crossings, at lookahead limits, and at the transient stop. Boundary exchanges
use whole ticks. A drive change between ticks wakes the harness for the next
whole tick, where it reports the final drive values. The default waveform includes
the accepted analog mesh, each settled exchange and the stop.

At each arrival the harness sends `ZAMS_COSIM <tick>`. The host delivers receiver
crossings through that instant and replies with the sense bits. The harness
applies them and sends `ZAMS_COSIM <tick> <drive bits>` using `$strobe`, after
same-time nonblocking assignments. The host settles those drives, seals the
tick and peeks for the earliest analog crossing. Each reservation covers up to 256 maximum solver steps in time. After
256 trial steps the host checks the explored prefix. A recoverable trial failure
sets the deadline to the last whole tick of the reported safe prefix,
limited by the current cap. If that prefix ends within the sealed tick, the
host advances one tick so the peer can supply a new drive. A public ACK contains the absolute decimal deadline in ticks.
The generated event harness advertises `ZAMS_COSIM_RENEW_V1`. A negative ACK
grants a private timer at its absolute value. On quiet expiry the harness sends
`ZAMS_COSIM <tick> RENEW` and reads the next grant in the same time slot.
After the first rollback, each public exchange starts with an eight-step
slice. Each uninterrupted private renewal doubles the slice up to 256 steps.
All slices share the original public budget. The solver stops searching once
it has established the first crossing. Only public arrivals exchange pins,
update pad feedback, add adaptive exchange rows, or select a checkpoint cut.
A fractional crossing is delivered on the first whole tick at or after it. A
receiver change caused by settling the drives is delivered at the next tick.

An earlier drive change preempts the deadline. The harness cancels the superseded timer. The harness reads each ACK 1 fs after the drive frame and
schedules the next deadline against absolute simulation time in the active region.
At a deadline the harness applies senses after active events. Split pads also wait for the first NBA pass before delivering the reply. Both harnesses read 64-bit integer `$time` at 1 fs precision and
exchange timestamps in units of `--tick 1ps|100fs|10fs|1fs` (default `1ps`).
The 1 fs ACK delay lets the postponed drive sample finish before the harness
blocks on the pipe. With a 1 fs tick the ACK read and the next tick's DUT
activity could occupy the same IEEE 1800 Active region, whose processes may
run in either order. At 1 fs, VPI reads the ACK in a read-only callback
before time advances. The final ACK contains
the stop tick itself. The host closes stdin and drains simulator output before
publishing either recording.

### 25 GHz clock recovery and time-to-digital conversion

The `tests/cosim/cdr_tdc` fixture recovers a 40 ps clock from an analog pilot
and measures data crossings delayed by 207, 393 and 287 fs. With a 10 fs tick
the SV converter reads 200, 390 and 280 fs. With a 1 ps tick it reads zero
for all three. Run the Icarus and Xezim recording comparison at 1 and 20
workers with both simulators available.

```sh
ZAMS_REQUIRE_XEZIM=1 cargo test --offline --locked -p zams-cli --test cosim cdr_tdc
```

### 50 GHz closed-loop clock recovery

The [cdr50 example](cdr50/loop.sp) uses a 20 ps unit interval (UI).
The [controller](cdr50/loop.sv) drives a resistive pad and measures the
returned edge against an analog pilot. It corrects the next period by the
measured phase error. A 12.5 mV bias shifts the pilot crossing by ±0.25 fs.
The [jitter meter](cdr50/loop.json) observes the analog feedback node
after the acquisition UI.

```sh
ex=crates/zams-cli/examples/cdr50
zams cosim --netlist "$ex/loop.sp" --connect "$ex/loop.json" \
  --sv "$ex/loop.sv" --top cdr50 --tick 1fs --sync auto \
  --save-at 4294967ps cdr.ckp --vcd-out cdr.vcd
```

The checkpoint lands 296 fs before the low 32 bits of simulator time wrap.
The test below restores it on the other simulator in both directions and
compares XWF2, event logs, VCD, TDC readings and jitter results at 1 and 20
workers. The two numbers on each `TDC` line give the recovered edge time
and the measured data delay in fs. Their sum estimates the data crossing.
For UI n from 1 through 100 the linear ramp crosses 0.5 V at
`4294928500.05 + 20000.1 * n` fs. The 5 ppm slip sweeps one 10 fs bin.

| Tick | RMS error against data crossings | Feedback TIE RMS |
| --- | ---: | ---: |
| 10 fs | 5.773431 fs | 5.0 fs |
| 1 fs | 0.576628 fs | 0.5 fs |

```sh
ZAMS_REQUIRE_XEZIM=1 cargo test -p zams-cli --test cosim cdr_tdc_50ghz -- --nocapture
```

## Synchronization

The default `--sync sv` uses the SV text protocol on standard input and output.
On Unix, `--sync vpi` builds a private C99 shim with `cc` once
per prepared Icarus or Xezim image. Each simulation gets its own Unix socket
in a private directory under `TMPDIR`. If the path is too long or the OS denies
the bind, the child inherits one end of a private Unix socket pair. The host
stops and reaps a peer after five seconds without progress during the handshake,
reply writes or shutdown. Once the banner arrives, the peer has five seconds
to send a complete frame, including the LF. Partial reads do not extend that
deadline. The next frame gets a fresh five seconds after the host finishes
processing the previous frame and flushes any reply.
VPI restore mutes DUT stdout until the shim reads the ACK for the cut tick.
The shim requires
1 fs simulator precision. In both modes it samples drives in a read-only
VPI callback after same-time NBAs, reads the ACK there and retains the
harness's 1 fs exit delay.

The socket starts with `ZAMS_COSIM_VPI_V1` followed by LF. Event peers then
send `ZAMS_COSIM_RENEW_V1` on its own line. The host accepts fragmented or
combined writes. Every frame ends in LF and uses a single space between fields.
An OPEN carries `ZAMS_COSIM <tick>` with an unsigned decimal tick. A DRIVE
repeats that header and adds the MSB-first logic vector (`0` for no drives),
two same-width captures for split pads, one 16-digit hexadecimal word per
packed real output, and the ADC strobe and code if configured. Logic digits
are `0`, `1`, `x` and `z`. Control frames use `RENEW` or `UNSETTLED` in place
of the DRIVE fields. A malformed or truncated frame stops the exchange.

In event mode, a change to a digital drive, packed real output or ADC strobe
preempts the current deadline. Changes between ticks share one exchange at
the next whole tick, even if the signal returns to its previous value.
The shim renews a private deadline only if the slot is still quiet at
`cbReadWriteSynch`. ADC strobe and code are sampled together in the
Postponed region. The code alone does not wake the peer.

For a new run, `--sync auto` selects VPI for Icarus and Xezim on Unix and SV for
command wrappers and other platforms. With `--restore`, it follows the checkpoint's
sync mode, which the selected backend must support. An explicit VPI request
outside the supported combinations fails. A compiler, loader or handshake
failure also stops a VPI run. Checkpoints require the same resolved sync
on restore, including when switching between Icarus and Xezim.

With `--mode sampled`, the first exchange takes place at time zero. Exchanges continue at the selected
period and always include the stop time, even for a shorter final interval.

1. After the active region at each tick, the harness sends `ZAMS_COSIM <tick>`.
   Rust advances the analog circuit with the previous drives, collects crossings
   through that tick, and replies with the current receiver bits.
2. The harness assigns the reply to the sense bus with a blocking assignment
   and drains nonblocking assignments at the same simulation time. It samples the drive bus in the postponed region. If the mapped drives
   change 64 times at the sample time, the harness reports an error. On success it sends
   `ZAMS_COSIM <tick> <drive bits>`. Both buses are MSB first, with the
   first mapped port in the low bits. An empty direction uses the word `0`.
3. Rust applies the drive changes together, settles and seals the analog tick,
   writes the waveform row, and acknowledges with `0`. The SV pipe harness reads the ACK
   1 fs after the sample and waits for the next scheduled sample. At the stop tick the host
   closes the reply pipe and drains the remaining simulator output.

Combinational outputs respond to the current receiver values even at time zero.
A receiver transition caused by settling the new drives is logged at that tick
and delivered to SV at the next sample. Multiple crossings between exchanges
appear individually in the event log. A drive pulse entirely between samples
has no analog effect. A DUT active-region read on the sampling edge observes
the preceding reply. A nonblocking drive update on that edge is sampled at the
current exchange.

## Recordings and backends

`--wave-out FILE` (alias `--wave`) selects the XWF2 file (default `cosim.xwf2`). Each row
contains `time_s`, settled voltages `v(node)` for the rails and mapped pads, and
four-state `d(port)` or `d(port[bit])` columns. Their numeric values 0, 1, 2 and
3 encode 0, 1, X and Z respectively. Packed-bit labels use LSB-relative indices.
The usual `zams wave` commands can read these columns.

`--mode event` defaults to `--wave-grid adaptive`. It records accepted analog
step endpoints and settled exchanges, including startup and stop. Interior rows
carry the previous drives and all receiver transitions through the row time.
A coincident exchange owns the row after settle. Adaptive row counts depend on
the analog step sizes and exchanges. Internal nodes in `probes` use the same
row times as the rails and pads.

Use `--wave-grid uniform` in event mode for rows spaced by the map's
`sample_ps`. Sampled mode always uses this uniform grid. Both include a final
row at the stop even when the last period is partial. Cosim checks the uniform
row count before launching SV. The limit is 10,000,000 rows including startup
and stop. For a longer run, use `--mode event --wave-grid adaptive` or
increase `sample_ps`. Event-mode XWF2 timestamps must identify a unique tick
and fit within 2⁵³ ticks (about 90.072 seconds at 10 fs).

On both grids, behavioral resistances are checked at committed segment
endpoints (including source corners), at settled exchanges and inside each
committed interval. Interior checks split the dense solution at behavioral thresholds, refine
candidate extrema and require a positive resistance bound over every committed
interval, independently of `sample_ps`.

`--event-log FILE` selects the UTF-8 tab-separated event log (default
`cosim.events`). Each event records time, direction, port bit and logic value.
The time field gives whole ticks in decimal followed by a dot and 16 hex digits
in units of 2⁻⁶⁴ ticks. Sub-picosecond logs start with `#tick_fs=100`,
`#tick_fs=10` or `#tick_fs=1`. A headerless log uses the default 1 ps tick.
The initial receiver
states, sampled drive changes and solver-localized receiver crossings contribute
to the printed `event_log_hash`, a 64-bit FNV-1a over the exact log bytes.

### Viewing and checking a recording

Add `--vcd-out cosim.vcd`, `--fst-out cosim.fst`, or both to the cosim command.
Exporting the saved pair offline produces identical files.

```sh
zams wave export cosim.xwf2 --format vcd --events cosim.events --out cosim.vcd
zams wave export cosim.xwf2 --format fst --events cosim.events --out cosim.fst
```

In GTKWave or Surfer, open `cosim` for VCD or `zams` for FST. FST keeps the
last sample of a flat voltage before a slope for piecewise linear interpolation.
Without `--events`, FST export uses only the recorded sample rows.

The `v(...)` signals are
sampled real voltages. The `d(...)` signals follow the four-state boundary
log, including receiver crossings between samples. Times round to the nearest
femtosecond with ties to even. Events at the same displayed time retain their
log order. Use `--probe` to select columns and `--start` or `--end` in seconds
to clip the display. A clipped trace starts with the last recorded values.

`--min-pulse-ps WIDTH` accepts a decimal width in picoseconds on either
command. It checks completed high and low pulses between consecutive known
edges on the selected pins across the full recording. X or Z interrupts the
edge pair. The check uses original Q64.64 timestamps, so equality passes and
a shorter pulse fails even when both edges display at the same femtosecond.
A failure identifies the pin, polarity and both original timestamps. Cosim
also accepts this check without a VCD or FST output file.

### Transient measurements and final probes

Use `--probe 'v(out),d(ready),r(code)'` for values at the final settled
exchange. Digital probes use the waveform encoding 0, 1, 2 (X), and 3 (Z).
Named islands accept qualified voltage probes such as `v(plant.out)`.
Both `--probe` and map `probes` accept `V(plant.out,ref)` to subtract the
local reference voltage. Both terminals must belong to the same island.
The voltage prefix accepts either case and island names retain their case.

Cosim prints the selected probes in order, followed by the decks’ `.meas tran`
results. Each measurement follows its island’s committed analog steps on
either wave grid. At a jump, FIND at the boundary takes the incoming value,
crossings can resolve at that instant, and DERIV at a discontinuity reports
`unresolved`. A final voltage probe includes the last DRIVE. Checkpoints
retain measurements accumulated before the saved exchange.

### Timing a run

`--profile` prints exclusive elapsed milliseconds from a monotonic clock.

| Bucket | Work measured |
| --- | --- |
| `compile_prep_ms` | Deck and recorder setup, harness generation and backend preparation |
| `sv_wait_io_ms` | Child startup, protocol processing, pipe I/O and waiting for child exit |
| `analog_open_ms` | Opening analog intervals and collecting receiver crossings |
| `analog_settle_ms` | Applying digital drives and settling each exchange |
| `analog_reserve_ms` | Negotiating event-mode deadlines |
| `grid_seal_record_ms` | Sealing ticks, recording rows, finishing, optional export and publishing files |

Icarus is the default (`iverilog -g2012` followed by `vvp -n`). Select Xezim
with `--digital-backend xezim`. Use `--digital-backend cmd --digital-bin PATH` to launch a
simulator wrapper directly. It receives the following argument vector and owns
the simulation's stdin, stdout and exit status.

```text
-s zams_cosim_harness DUT.sv HARNESS.sv
```

A wrapper can define `AMS_STDIN_FOPEN` to read replies through `/dev/stdin`.
Ordinary DUT stdout passes through. The command requires every scheduled frame
and a successful simulator exit before publishing the files. Both outputs require new paths. If a concurrent writer claims the event path after
the wave is published, the command reports the conflict and leaves the wave in place. Set `--threads`
to an analog solver worker budget from 1 through 20.

### Active RTL profile

The `benches/active_controller.sv` DUT clocks 257 live 32-bit lanes and
reduces their taps onto a loaded analog pad. The table records one event-mode
Icarus 12.0 run per grid on an i7-12700, using the Cargo test profile at
optimization level 1, with the default 20-worker budget and `--save-at 20`. The 2,048 ps
run used 15 IPC exchanges, including 8 digital exchanges. The host also
completed 44 private renewals. Both grids produced trajectory hash
`606debe545ec3eb1` and event hash `c3ef06382a2c493c`. Timings are elapsed
milliseconds on this host.

| Profile bucket | Adaptive | Uniform |
| --- | ---: | ---: |
| `compile_prep_ms` | 10.672361 | 11.123124 |
| `sv_wait_io_ms` | 195.653274 | 196.478592 |
| `analog_open_ms` | 0.076391 | 0.082836 |
| `analog_settle_ms` | 0.618383 | 0.678203 |
| `analog_reserve_ms` | 8.387070 | 8.619887 |
| `grid_seal_record_ms` | 1.891342 | 1.895583 |

```sh
CARGO_PROFILE_TEST_OPT_LEVEL=1 cargo test --offline --locked -p zams-cli --test cosim \
  active_controller_profile_and_private_cuts_match_the_legacy_peer -- --nocapture
```

### Zero-PDK buck and LDO baseline

The `tests/cosim/pmic/buck_ldo` fixture runs for 100 µs. An SV controller
samples a hysteretic receiver every 500 ns and drives a 350 ns pulse when
the LC buck output needs charge. A current-limited behavioral pass element
feeds a 1.2 V LDO from the buck. A 20 ns load edge adds 20 mA at 40 µs and
removes it at 70 µs. The test checks each pulse decision, the buck voltage
envelope, and the LDO's light-load, heavy-load and recovered voltages.

The deck uses `.tran 2n 100u`. By default its 2 ns step caps the solver.
An explicit `--max-step 20n` overrides the cap in seconds.
`--errpreset liberal|moderate|conservative` overrides the deck's local
truncation error budget. Both options apply in event and sampled modes.
The baseline uses `--wave-grid uniform` with a 50 ns `sample_ps` period.
The adaptive PMIC test uses a voltage-dependent load and checks
`mesh_evictions=0` over the full 100 µs transient. It also checks that
`peak_history`, the largest number of retained mesh states observed at OPEN
or DRIVE settlement, stays within 260. Both counters cover the current run
or the suffix after restore.

From the workspace root, this test prints all six profile buckets and checks
byte parity when Xezim is available.

```sh
cargo test --offline --locked -p zams-cli --test cosim pmic:: -- --nocapture
```

One event-mode run per backend, opt-level 1, one analog worker,
`--max-step 20n --errpreset liberal --wave-grid uniform --profile`. Both runs recorded 2,001 rows
in 324 exchanges with event hash `6c2c91516db7c380`. Times are host-specific.

| Exclusive time (ms) | Icarus | Xezim 0.11.7 |
| --- | ---: | ---: |
| `compile_prep_ms` | 6.30 | 1.62 |
| `sv_wait_io_ms` | 54.59 | 130.73 |
| `analog_open_ms` | 1.31 | 2.06 |
| `analog_settle_ms` | 30.28 | 38.85 |
| `analog_reserve_ms` | 363.79 | 376.58 |
| `grid_seal_record_ms` | 6.66 | 9.33 |

To compare two builds, compile the baseline and candidate with the same
profile, then pass both executables to the benchmark.
It compares the uniform and adaptive recordings against their respective
baselines and checks the median of five warm, alternating timing pairs.

```sh
python3 crates/zams-cli/benches/cosim_pmic.py /path/to/baseline/zams /path/to/candidate/zams
```

## First-order continuous-time delta-sigma signoff

The [CTDSM example](ctdsm/) drives a clocked SG13G2 PSP103 StrongARM latch
from a continuous-time loop filter. The filter integrates the input minus the
DAC voltage with unity-gain angular frequency 5 × 10⁸ rad/s and DC gain 16.
At startup the 64 Ω DAC drives 125 mV relative to the common-mode node through
its `dc_g` and `dc_j` stamp. Each latch decision selects 0 or 250 mV for the
next feedback interval. The SV decimator counts ones over four decisions.

Run the signoff from the workspace root with the SG13G2 OSDI bundle, its
ngspice-47 executable, Icarus, Xezim and Python 3 installed. Set
`ZAMS_OSDI_DIR` to the bundle directory and `XEZIM_BIN` to the Xezim executable
if it is outside `PATH`. The test stages the model card and device includes.

```sh
ZAMS_REQUIRE_XEZIM=1 cargo test -p zams-cli --test cosim psp103_ctdsm_signoff -- --ignored --nocapture
```

The 22.88818359375 MHz input makes three cycles in 32 decimated samples.
The periodic Hann measurement sums the three fundamental bins and counts all
remaining non-DC power through bin 8 as noise and distortion. Walden and
Schreier use the energy delivered to the modeled latch rail from 3,865 ps
through 134,937 ps, including the last conversion period. The behavioral
filter, DAC and SV decimator have no modeled supply consumption.

ngspice starts from DC with the recorded DAC commands and a buffered gm-C
filter. It independently resolves both latch outputs, reconstructs every
decimated word and integrates rail power over the same aperture. The timing
gate checks 20 ps setup and hold at the capture clock on both the analog
crossings and the SV-visible edges. Each backend saves during a partially
accumulated decimation word and compares its restored samples, events and
measurements against the uninterrupted run.

## SG13G2 PSP103 closed-loop benchmarks

Run the live benchmarks from the workspace root with Icarus, Xezim, Python 3
and the SG13G2 bundle installed. Set `ZAMS_OSDI_DIR` if the bundle is outside
`third_party/osdi`.

```sh
cargo test --offline --locked -p zams-cli --test cosim psp103 -- --ignored --nocapture
```

The three-bit SAR uses a weighted resistor DAC and a PSP103 differential pair
with a current mirror load and CMOS output buffer. Its SV controller converts
0.80 V and 0.95 V to codes 5 and 6 on a 1.2 V supply. The CP-PLL uses an SV
phase-frequency detector, a PSP103 source/sink pump, an RC loop filter and a
supply-tuned three-stage PSP103 ring oscillator. The test checks each UP/DOWN
pulse against the reference and feedback edges, and checks the last four VCO
periods against the 420 ps reference within 1%.

Each run prints `ipc_exchanges`, the count of completed sense/drive exchanges
including startup and stop. The `exchanges_*` counters break this total down by cause,
with replayed prefix exchanges counted under `exchanges_replay`. The host reports
`private_renewals`, `committed_steps` and `replayed_steps` separately.
The host also reports the solver’s `rollback_count`
and `wasted_steps` (discarded accepted steps). The parity tests request
`--wave-grid uniform` in both modes to record the full 1 ps grid. They
require at least 20× fewer exchanges in event mode and byte-identical XWF2
recordings and event logs across both modes and both solver worker budgets (1
and 20).

| Benchmark | Fixed exchanges | Event exchanges | Fixed / event | Receiver crossings | Max replay error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Comparator SAR | 6,651 | 34 | 195.62× | 3 | 0.0071 ps |
| CP-PLL | 7,001 | 69 | 101.46× | 33 | 0.0377 ps |

The independent replay starts ngspice-47 from DC on the same TT model cards
and netlist. It converts the logged digital drive changes into PWL pull-up and
pull-down conductances with 1 fs transitions. It solves the receiver and supply
voltages with a maximum step of 0.1 ps and interpolates each crossing of the
live-rail hysteresis thresholds. The test requires matching initial state,
edge count and polarity, and at most 1 ps error on every edge.

### Signed comparator offset and SAR calibration yield

The `sar_yield` fixture applies a signed input-referred `Voffset` to a
resistively loaded SG13G2 PSP103 differential pair at 27 °C. Its receiver
switches at ±2 mV across the two drain nodes. The three-bit SAR converts all
eight bin centers from 75 mV to 1.125 V on a 1.2 V supply. The SV controller
then applies DAC code 4 against a known 600 mV input and uses four successive
comparisons to set a trim DAC with an 18.75 mV input-referred step. It repeats
the eight conversions with that trim. A die passes a sweep when it returns
all eight expected codes in order.

The MC gate uses a zero-mean Gaussian offset with 80 mV standard deviation
and seed 137. It compares the ordered MC rows with 1 and 20 worker budgets
on both Icarus and Xezim. For each draw a standalone cosim run reproduces
both MC hashes. A separate ngspice-47 transient starts from DC with the same
offset and the recorded DAC drives. Both analog simulations cap the step at
0.1 ps. The gate compares every hysteretic crossing to within 1 ps and reads
the independent receiver at all 52 decision strobes per die, including the
four calibration decisions.

Of the 16 simulated dies, 10 passed all eight codes before calibration
(62.5%) and 16 passed after calibration (100%). Input-referred offsets
ranged from −163.096 to +112.190 mV and trim codes ranged from 0 to 14.
All 680 crossings matched ngspice-47 in count and polarity. The largest
absolute timing difference was 0.006044 ps.

Step size matters on the +112.190 mV draw. Near 2,802 ps the ngspice
differential output approaches the −2 mV threshold. At 1 ps and 0.25 ps
maximum steps, cosim reported an extra falling and rising edge there.

```sh
ZAMS_REQUIRE_XEZIM=1 cargo test --offline --locked -p zams-cli --test cosim \
  psp103_sar_signed_offset_calibration_mc_yield -- --ignored --nocapture
```

### Coupled ring VCO and pass LDO

The two-deck fixture clocks a switched load from every fourth ring edge.
The pass LDO's power-good receiver reverses the VCO charge pump on droop
and sheds the load on the next rising edge. The ring deck uses a 1 ps
maximum step and the LDO uses 25 ps. The isolated replay drives only the
LDO from the recorded load-pin transitions and compares its accepted-step
count, power-good crossings and every voltage sample on a 5 ps grid.

With Icarus, Xezim (`XEZIM_BIN` or on `PATH`) and the SG13G2 bundle installed,
run the fixture with

```sh
cargo test --offline --locked -p zams-cli --test cosim psp103_ring_vco_pass_ldo_islands -- --ignored --nocapture
```

### Adaptive grid measurements

Five warm pairs per deck and worker budget used Icarus, the same local
filesystem and the optimized development build (opt-level 1). Each pair
started a new cosim process for each grid. Timing includes harness preparation,
simulation and publication. The first pair warmed both grids and was excluded.
Subsequent pairs alternated execution order. Host time sums the exclusive
profile buckets other than `sv_wait_io_ms`.

| Circuit | Workers | Five uniform/adaptive wall-time pairs (ms, rounded) | Median wall ratio (range) | Median host ratio |
| --- | ---: | --- | ---: | ---: |
| SAR | 1 | 575/578, 581/571, 586/599, 596/593, 608/596 | 1.005 (0.978–1.019) | 1.004 |
| SAR | 20 | 599/590, 591/588, 588/574, 584/579, 588/586 | 1.009 (1.005–1.024) | 1.008 |
| CP-PLL | 1 | 1420/1415, 1450/1404, 1425/1395, 1411/1391, 1408/1428 | 1.014 (0.987–1.033) | 1.013 |
| CP-PLL | 20 | 1401/1394, 1463/1439, 1436/1426, 1426/1431, 1405/1408 | 1.005 (0.996–1.017) | 1.005 |

The adaptive mesh produced 6,734 SAR rows and 7,773 CP-PLL rows. All event
bytes matched between grids and worker budgets. The SAR hash was
`fd0a60fcabf404a8` and the CP-PLL hash was `721f6cbb47ba7d29`. Every column
matched bit for bit at the 35 and 71 shared timestamps, respectively.

```sh
python3 crates/zams-cli/benches/cosim_grids.py "$CARGO_TARGET_DIR/debug/zams" "$ZAMS_OSDI_DIR"
```

The multi-domain fixture drives a PSP103 cross-coupled level shifter from a
nominal 0.8 V core with a moving return. A PMOS pass device and feedback
amplifier power the output domain. The ngspice-47 replay uses the same
transistors and independent conductance ramps and load stamps. Its LDO rail
span ranged from 1.7050 to 1.7992 V through a 70 µA load step. The three
receiver edges agreed within 0.016 ps. RMS error was 0.041 mV at the translated
output and 0.0015 mV at the regulated supply.
