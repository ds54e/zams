# CLI reference

## Install

Linux builds (`x86_64`, `aarch64`) require `glibc 2.28+` (Ubuntu 20.04+, Debian 10+, RHEL 8+, or AlmaLinux 8+). The installer verifies SHA-256 before extraction. `ZAMS_INSTALL_DIR` defaults to `$HOME/.local/bin`.

```bash
(
  set -euo pipefail
  tmp=$(mktemp -d)
  trap 'rm -rf -- "$tmp"' EXIT
  bin_dir="${ZAMS_INSTALL_DIR:-$HOME/.local/bin}"
  tag=v0.58.1
  asset="zams-$tag-linux-$(uname -m).tar.gz"
  url="https://github.com/ds54e/zams/releases/download/$tag"
  (
    cd -- "$tmp"
    curl -fsSLO "$url/SHA256SUMS"
    curl -fsSLO "$url/$asset"
    awk -v file="$asset" '$2 == file {print $1 "  " file}' SHA256SUMS | sha256sum --check --strict -
    tar -xzf "$asset" zams
  )
  install -Dm755 "$tmp/zams" "$bin_dir/zams"
)
```

If needed, run `export PATH="${ZAMS_INSTALL_DIR:-$HOME/.local/bin}:$PATH"` or use the full binary path.

- On Windows (`x86_64`), get `zams-v0.58.1-windows-x86_64.zip` and `SHA256SUMS` from [GitHub Releases](https://github.com/ds54e/zams/releases/tag/v0.58.1). Verify with `Get-FileHash`, extract `zams.exe` and add its folder to `PATH`.
- On Apple silicon, verify `zams-<tag>-macos-aarch64.tar.gz` (CLI only) against `SHA256SUMS` with `shasum -a 256` before extracting `zams`.
- Build from source with `git clone --branch v0.58.1 https://github.com/ds54e/zams && cd zams && cargo install --locked --path crates/zams-cli`.
- In GitHub Actions use [setup-zams](../.github/actions/setup-zams/action.yml) with `version: v0.58.1`.

## Do this first

```sh
zams --version
zams demo --json
zams my_circuit.sp
zams my_circuit.sp -o out.zwf   # .tran deck, no --probe needed
zams sim --help
```

Expect `zams 0.58.1` and a 1 V divider. Use `zams my_circuit.sp --json` for JSON output. For `sim --wave-out` or `--verify-ngspice`, select signals via `--probe 'v(out)'`, `.print`, `.save` or `.probe`. `.meas` alone selects none. Check the command and mode first, for example `zams mismatch dc --help`. Offline, look up the matching section of the [help transcript](cli-help.txt).

`zams <deck>` and `zams sim` default to `--threads 1`. A bare deck accepts 1–20 workers. Adding `--preset` to a positional deck selects the `sim` command and its limits. `sim` accepts 1–256 or `auto` (up to 8 CPUs). Use `--profile` to see `sim threads=N`. Sweep and analysis commands such as `dc`, `ac` and `noise` default to 20 workers. Check each command’s help for limits.

Single-analysis commands accept a positive integer in an ngspice `.control` line such as `set num_threads=4` and keep the CLI worker budget. Batch execution applies the setting up to the available CPU count.

`zams sim --step-ladder sqrt2` uses two levels per octave and advances after three consecutive accepted steps with normalized error ≤0.28. Error checks and breakpoints still apply. Fixed linear circuits (including RLC networks and controlled or floating voltage sources) can reuse sparse LU for identical integration coefficients. Keep the policy on restart. The default follows `--reduced-newton`. Use `--step-ladder on` for eight levels per octave.

<a id="23-primary-commands"></a>
<a id="26-primary-commands"></a>

## 33 primary commands

| Task | Commands and selectors | Contract |
| --- | --- | --- |
| Verify installation | `demo` | In-memory divider and RC |
| Bias and time | `op`, `dc` (`--tf`, `--gm-id`), `sim` (`--soa`) | [Deck syntax and outputs](netlists.md) |
| Re-simulate an ECO | `delta` | [Verified transient partition reuse](#sizing-edits-and-rpc) |
| Linearize and drive | `ac` (`--xf`, `--pz`), `noise`, `stb`, `rf`, `pss` (`--pac`, `--pnoise`), `hb`, `sp` | [Analyses](analyses.md) |
| Measure a fixed-clock eye on a deck | `eye` | [Eye measurements](analyses.md#eye-measurements-and-clock-recovery) |
| Rank oscillator parameters | `osc` (`--sens`) | [Frequency adjoint and white phase noise](oscillators.md#oscillator-frequency-sensitivities) |
| Characterize cells | `char` (`--lvf`, `--lvf-mc`, `--power`) | [Liberty and IBIS](analyses.md#cell-characterization) |
| Check PDN wires | `emir` (`--pdn-solver`, `--sens`, `--thermal-sens`) | [EM and IR drop](analyses.md#em-and-ir-drop) |
| Rank converter and aging sensitivities | `pmic --sens`, `aging --sens` | [Switching power](pmic.md#converter-sensitivities) and [MOS1 aging](reliability.md#mos1-aging-sensitivities) |
| Vary parameters | `sens`, `mc`, `mismatch dc/ac/tran/stb/hb`, `study sim/pss/mc` | [Variation and yield](analyses.md#variation-and-yield) |
| Differentiate switched circuits | `swcap` (`--mode saltation` or `--mode swcap`) | Switch crossings and two-phase MOS1 charge transfer. See `zams swcap --help` for the supported topology. |
| Optimize a design | `opt` | [Adjoint sizing, yield targets and PVT margins](#sizing-edits-and-rpc) |
| Rank parameter sensitivities | `fom analog/ldo/comparator/sram/converter` | [Analog figures of merit](#analog-figures-of-merit) |
| Share Monte Carlo draws | `study` | [Study examples](../crates/zams-cli/examples/study.md) |
| Couple domains | `cosim` | [HDL and pins](cosim.md) |
| Serve agent requests | `rpc --stdio` | [Stateful JSON-RPC 2.0](#sizing-edits-and-rpc) |
| Diagnose and compare | `compat`, `why`, `check` | [Dialect compatibility](netlists.md#deck-compatibility), static inspection, live solve, reference comparison |
| Certify repeatability | `cert` | [Bit-exact transient replay](#certify-transient-repeatability) |
| Process recordings | `wave` | [Offline queries](#waveforms) |
| Manage models and RC | `pdk install/rollback/doctor/inspect/compile/check-bin/rc` | [Model inputs](pdk.md) |

For Liberty characterization, `zams char --liberty cells.toml --out cells.lib`
accepts static CMOS `.subckt` definitions selected by `subckt` or `subckts`.
Use `[[corners]]` for separate PVT libraries. See the [three-corner example](../crates/zams-cli/tests/characterize_subckt/library.toml).

For rare-event yield checks, use `yield` or its alias `six-sigma`. Use `fork campaign` for alternative parameter values at a saved time, `fork tree` to branch at several times, or `fork zoom` to inspect a shorter interval. For model reduction, `rom` and `reduce` are aliases for `pdk rc` and accept `--method prima` or `--method pod-deim`.

Select one slash-separated mode. Most analyses accept `--netlist FILE`. Quote probes such as `'v(out),i(Vin)'` to protect parentheses. Direct `zams circuit.sp` runs the deck analyses in order. Use `zams -b -r plots.raw circuit.sp` for batch output.

See the [current CLI and JSON reference](contract.md) and [agent JSON contracts](schemas.md) for `zams wave summary FILE.zwf --json` and `zams why DECK --live --json`.

For [AC design gradients](sensitivity.md#design-sensitivities), `sens --design` accepts `--analysis ac --source Vin`. The deck's AC phasors still determine the excitation. For waveform comparisons across corners, `zams study --help` lists the required `equiv --pvt` tolerances.

## Certify transient repeatability

```sh
zams cert circuit.sp --probe out --preset ax --workers 1,4 --out proof.json
zams cert circuit.sp --verify proof.json --json
```

Choose `cx` (default), `ax` or `mx` for `cert`. For one transient run, D0 compares two independent single-worker solves.
D1 checks the same preset across the requested worker counts. Both compare
every print time, node voltage and the first crossing time halfway between
the minimum and maximum sampled voltages. A flat trace uses its first time.
The comparison distinguishes signed zeros. It measures repeatability within
a preset and makes no accuracy claim across presets.

`--out` saves a passing certificate with the exact binary64 samples.
`--verify` reruns the saved probe, preset and worker set. It checks the
executable and deck digests, ISA tier and sample bits. A mismatch exits 1.
Use `--thread-set 1,2,4` to include additional worker counts.

## Analog figures of merit

Run `zams fom --help` to see the five modes and their deck requirements.
For an amplifier with the default connections, use
`zams fom analog amp.sp --param M1.w,Rload --json` to compare how transistor
width and load resistance affect gain and offset. Omit `--param` to include
all supported parameters.

Each entry in `summary.metrics` ranks its `sensitivities` by decreasing
`|p × dF/dp|`, where `p` is the nominal parameter value and `F` is the figure
of merit. The `derivative` and `scaled` fields retain their signs.

## Sizing, edits and RPC

Use `opt` to minimize a DC or terminal transient expression. Repeat `--param`
for each bounded root parameter. The example targets 0.6 V at the end of
the transient and checks a 0.55 V lower limit.

```sh
cat > base.sp <<'SPICE'
* Divider
.param top=2k
V1 rail 0 1.2
R1 rail out {top}
R2 out 0 1k
.tran 1n 4n
.save v(out)
.end
SPICE
zams opt base.sp --param top=500:3k --objective 'v(out)=0.6;v(out)>=0.55' --budget 64 --json
sed 's/top=2k/top=1k/' base.sp > edited.sp
zams delta base.sp edited.sp --json
```

The default `--method dbo` explores the parameter box before local SQP
refinement. Select `--method sqp` for local steps alone. For `--sigma N`,
give only limits and append `:STDDEV` to each independently varying parameter.
Start inside the limits. For `--method pvt`, give a single terminal voltage
limit or window and specify `.param vdd` and the transient corners in the deck.
The budget counts designs, including backtracks. A design may need multiple
circuit evaluations for yield or corners. Check `summary.converged` separately
from the pass or fail verdict on the limits.

For DC decks, use `zams opt` with one of these `--mode` values. Omit
`--method` and parameter standard deviations when selecting a mode.

| Mode | Inputs and result |
| --- | --- |
| `wcd` | Supply `--process` and `--covariance` to maximize the minimum signed distance to the limits in standard deviations. |
| `minimax-pvt` | Minimize the worst objective across `.step`, `.temp` or `--corners`. Check the active corners and stationarity residual. |
| `pareto` | Give two objectives and use `--weights` to sample trade-offs. The summary selects the smallest first objective. |
| `multifidelity` | Supply a reduced model with `--low-deck`. Zams checks feasibility and stationarity on the original deck. |

For a [deck-driven centering plan](schemas.md#deck-driven-centering), use
`zams study center plan.json --adjoint`. Check `summary.center.gradient_provenance`
for the gradient method and any finite-difference fallback. To screen a
fixed grid, use [`study sim --prune`](#worst-operating-point-on-a-pvt-grid).

`delta` solves the base transient and checks whether it can reuse partitions
for the edit on its backward Euler grid. Inspect `summary.certified` for
verified reuse or `summary.fallback_reason` for a full solve. The waveform
and `summary.endpoints` describe the edited deck in either case.
Use `delta --sens` to rank scalar edits at DC or one AC frequency, or
`delta --pex-sens` to rank extracted RC nets and coupling pairs at one frequency.

Use `zams why pex block.sp --old-spef old.spef --new-spef new.spef --spec td`
to rank edits by their effect on a measurement named `td`. Replay keeps
the original pin bindings. A residual outside tolerance exits 5.
For a separate transient sensitivity check, `sens --emit-ngspice DIR` writes
a nominal deck, three perturbations and a manifest to an existing directory.

Start `zams rpc --stdio` to work with an inline, self-contained SPICE deck.
Send one JSON-RPC request or batch per line. Use the session ID returned by
`session.open` in subsequent calls. A fresh server starts at 1.

```sh
zams rpc --stdio <<'RPC'
{"jsonrpc":"2.0","id":1,"method":"session.open"}
{"jsonrpc":"2.0","id":2,"method":"session.load_deck","params":{"session":1,"deck":"V1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n.op"}}
{"jsonrpc":"2.0","id":3,"method":"sim.run","params":{"session":1,"analysis":"op"}}
{"jsonrpc":"2.0","id":4,"method":"session.close","params":{"session":1}}
RPC
```

Each reply is flushed before the next line is read. Notifications receive
no reply. Close stdin to stop the server. See the [JSON contract](contract.md#versioned-json-schemas).

## Worst operating point on a PVT grid

For a static SPICE deck with parameters `proc` and `supply`, find the
largest `v(out)` across all 27 points. Omit `--prune` for exhaustive cold
operating points, or use `--worst min` for the smallest voltage.

```sh
zams study sim --analysis op --corner lot=divider.sp --probe 'v(out)' \
  --set proc=0.98,1,1.02 --set supply=1,1.2,1.4 --temp 0,27,54 \
  --prune --source Vdd --json -o grid.json
```

Each named deck has a separate grid. With `--prune`, Zams solves every
point at a minimum or maximum of any varying axis. The first such point
supplies a DC adjoint for the selected independent voltage source (default
first DC voltage source). The source can stay fixed while other parameters
or temperature vary. Both OP modes require static built-in SPICE devices.
They reject OSDI and switch decks.

For grounded RC networks with sufficient conductance to fixed rails,
Kirchhoff's current law bounds the voltage prediction error at each
interior point. The bound includes `rshunt` conductance. Junction `gmin`
adds no conductance to this passive network. `--prune-safety` scales the
error radius by a finite factor of at least one.

Zams solves a point directly if it has a negative resistance, a diode or
MOS device, an `.ic` or `.nodeset` hint, or a `reltol`, `abstol` or `vntol`
above the solver default. Ties, overlapping intervals and other points
without an enclosure also receive cold solves. The guarantee covers the
specified grid only.

`summary.worst_corner` identifies the first winning point in input order.
`summary.worst_value` comes from a solve. `summary.certified_bound` is the
largest skipped upper endpoint for a maximum or the smallest skipped lower
endpoint for a minimum. It is null when all points were solved. The complete
file includes each point's coordinates, value and interval. A skipped point
has `pruned: true` and a null value.

## Presets and accuracy

For `sim`, `cx` has the tightest settings, followed by `ax`. The `mx` and `vx` presets share time-step and tolerance defaults. Use `cx` as the reference when qualifying a faster preset. Transient device latency (TRAL) can reuse earlier device evaluations.

| Transient preset | Defaults | Use |
| --- | --- | --- |
| `--preset cx` | Prune unobserved floating capacitor stubs. TRAL and reduced Newton off | Establish a reference trajectory |
| `--preset ax` | Also fold parallel devices and use reduced Newton. TRAL off | Check timing at the deck tolerances |
| `--preset mx` | Add SpiceTrap, liberal LTE, a `2.5e-4` reltol floor, 10 GHz TICER and certified TRAL where supported | Screen functionality, then verify critical edges with `ax` or `cx` |
| `--preset vx` | Use the `mx` time and RC settings with reduced Newton and solver-managed OSDI dormancy. TRAL off | Evaluate clocked arrays and mostly idle logic |
| Omitted (default) | Keep the deck topology and tolerances. Reduced Newton off, TRAL on where supported | Run the deck without preset optimizations |

With `rshunt`, positive `cshunt` or `--cmin`, the simulator keeps every named node for its shunt. It skips floating capacitor stub pruning, MiM capacitor folding and inline TICER, even with an explicit `--rc-fmax`. A zero `cshunt` has no effect.

Use `zams sim --netlist deck.sp --preset vx` or `zams deck.sp --preset vx` for a deterministic transient. A qualified BSIM4 or PSP103 device can sleep when every terminal and private voltage moves by at most 250 µV between accepted steps. During Newton iteration the voltages must stay within 125 µV of the native linearization. The solver predicts current and charge separately and balances electrical currents and charge transfers on the bulk or implicit ground return. A private block can reuse its factors only for the same Jacobian, integration coefficient and passive stamp.

- With standard OpenVAF libraries, the solver skips sleeping devices and evaluates the remaining devices in descriptor order. It packs them into batches when the library supports batch evaluation.
- With a batch SIMD BSIM4 adapter that provides the MX hot path, `vx` also requests the native `mx` bypass threshold of 100 µV. Active devices retain native fast residuals and fused stamping where supported. A native prediction cannot seed another solver tangent. Batches that sleep entirely skip the native call. Savings on partially active batches depend on the adapter and circuit.

A voltage excursion wakes the device. Failed contraction and current-balance checks wake devices that write to failing rows, including private rows. A rejected step discards speculative tangents. A cold stage retry evaluates all devices. Use `--profile` to distinguish solver skips (`dormant_evals`) and wakes (`wake_events`) from native bypass hits (`in_c_bypass_hits`). Qualify switching thresholds and floating-node voltages against `cx` before relying on this approximation.

`vx` requires `--reduced-newton on` and `--tral off`. It excludes transient noise, checkpoint and incremental runs, clock windows and analysis snapshots. Other devices use their usual native evaluation.

With adaptive reduced Newton and no noise, `mx` scales the step ceiling by six. It supports certified TRAL on planar BSIM4 and leaves TRAL off when the native bypass handles SKY130 or mixed OSDI devices. Its chord depth is 2 with `bsim4_ecl` devices and 1 otherwise. Explicit flags take precedence.

For exploratory cx/ax runs `--accuracy fast` supplies `chgtol=1e-14` and `trtol=7` where the deck omits them. See [charge tolerance](limits.md#transient-charge-tolerance).

`--reduced-newton` defaults to off with cx and on with ax, mx and vx. With `auto`, the solver enables it if it can eliminate at least 2048 passive rows, at most a quarter of all rows remain, and every passive component fits the limits below. The decision is made once per sweep point and also sets the default for `--step-ladder`. In mx, `auto` skips capacitor lumping. The solver keeps passive components with more than 256 boundary terminals in the sparse system. For each remaining component, it estimates the cost of the dense boundary correction and three passes over the interior per boundary column. If any estimate exceeds 32 MiB, the solver skips reduced Newton and uses the full system. Reduced-Newton checkpoints and prefix-cache entries include this policy in their keys. Regenerate older reduced-Newton checkpoints before restarting with this version.

For eligible unobserved passive RC blocks, `mx` can evolve a certified block Lanczos model in modal coordinates. A probe on an interior node keeps that block in physical coordinates. Select probes before starting the transient and keep them consistent on restart. Recheck critical edges with `ax`. See the [five-conversion comparison](benchmarks.md#v0420-sky130-11-bit-sar-adc).

For sparse Newton solves, `--sparse-lu-mode cross-stage` reuses pivots by default. Choose `full` to factor each stage or `stale-lu-gmres` to try the last LU as a GMRES preconditioner. With `--json` or `--json-out`, `stale-lu-gmres` reports LU and GMRES counts and steps serially even with `--clock-period`. Without a JSON report, eligible runs can use [parallel clock windows](#parallel-clock-windows).

Set `--ordering-policy amd|auto-pex|nd` independently. The default is AMD. On eligible patterns, `auto-pex` uses nested dissection only if symbolic fill drops by more than 10% relative to AMD.

## Parallel clock windows

Use `zams sim --clock-period T` on a clocked transient with at least two full periods. Set `T` to a positive time aligned with source breakpoints. The solver distributes windows across `--threads`, with one worker per solve. It verifies the restart state at each boundary in order. Use `--verbose` to inspect certified windows, sequential corrections and any serial fallback.

```sh
cat > clock.sp <<'SPICE'
* Pulse train
.param t=100n
Vclk in 0 PULSE(0 1 0 {t/8} {t/8} {t/8} {t})
R1 in out 1k
C1 out 0 500f
.tran {t/8} {8*t} 0 {t/128}
.end
SPICE
zams sim clock.sp --probe 'v(out)' --wave-grid accepted --wave-out clock.zwf \
  --clock-period 100n --threads 4 --verbose --json
```

This example records the accepted steps of eight periods. Dense print samples, off-grid clock stops or unsupported histories can require a serial run. Omit `--clock-period` when using `--actimes`, `--stbtimes`, `--incremental`, `--restart`, `--restore`, `--save-state` or `--flight-record`.

## Output schemas and exits

Use `--json` for [zams.result/2 and the exit table](contract.md#exit-codes).
The document includes structured diagnostics on failure. Read the ordered
columns and rows under `runs[].table`. Repeat `-o` on a deck for complete
files, for example `-o out.zwf -o out.json`. Stdout tables show up to 20 rows.
[OpenSTA path checks](sta-paths.md) report timing separately from agreement.

## Check manifest v2

Save this as `cases.json` beside the [divider](../crates/zams-cli/examples/divider.sp) (without a checkout, fetch https://raw.githubusercontent.com/ds54e/zams/v0.58.1/crates/zams-cli/examples/divider.sp). Run `zams check --manifest cases.json --determinism-threads 1,4 --json`.

```json
{
  "schema_version": 2,
  "cases": [{
    "name": "divider", "netlist": "divider.sp", "analysis": "tran",
    "probe": "v(out)", "preset": "cx",
    "meas": [
      {"name": "last_edge", "min": 3.4e-9, "max": 3.6e-9},
      {"name": "sample", "target": 0.5, "abs_tol": 1e-6}
    ]
  }]
}
```

| Level | Fields and constraints |
| --- | --- |
| Root | Required integer `schema_version` 2 and nonempty `cases` array. Optional `grid_mode` and `prefix_time` defaults. Missing version or v1 exits 3 |
| Case | Unique `name` and `netlist` required. Paths relative to manifest. Optional `analysis` (tran default, dc, ac, noise), `probe` string, `preset`, `golden_csv`, `grid_mode`, `meas`, applicable limits and `prefix_time` in seconds |
| Measurement | For tran, dc or ac give `name` and one or both inclusive `min`/`max`, or `target` with `abs_tol` and/or `rel_tol`. Error bound = absolute tolerance + relative tolerance × absolute target. Apply at every matching point |
| Grid | `strict` by default. `interpolate` or `pwl` uses both sets of breakpoints. The reference must cover the candidate |
| Limits | Only tighten defaults. `max_abs_v` 0.002 V, current tolerance max(1 nA, 1% of reference) capped by optional `max_abs_a`, `max_abs_db` 0.1 dB, `max_abs_deg` 1° wrapped, `max_noise_pct` 1% |

Use corresponding analysis CSV columns for references. For DC, keep the sweep
columns that `zams dc` writes before the probes, including names such as `temp`
or `r1`. An unswept operating point has only probe columns. For AC use full
CSV or a probe with magnitude or magnitude_db and/or phase_deg. Noise uses PSD columns.

For worker comparisons, `--determinism-threads 1,4` requires identical CSV hashes. A smoke run without assertions is COMPLETED. A violated assertion or an unresolved measurement with a manifest bound is FAIL. An undecidable assertion or missing comparison evidence can produce INCONCLUSIVE. In JSON, each FAIL or INCONCLUSIVE case includes a `diagnostics` array. For a measurement violation, `failed_measurement` gives the name, value and applicable bounds or target and tolerance. For simulation errors inspect `zams why --netlist circuit.sp --live`. Static `why` alone can report findings and still exit 0.

## Diagnose convergence and check electrical rules

Run `zams why convergence circuit.sp --json` to replay the active solves. A failed
solve exits 4. In `summary`, inspect `causes` for ranked elements and source
lines, `residuals` for up to five rows at or above tolerance, and
`recovery` for the ordered Newton and continuation attempts. The doctor checks
behavioral thresholds one control at a time around the failed bias. A jump,
slope break, pole or domain boundary is evidence to inspect. A failure before
Newton can have no numerical rows.

To try a transient shunt explicitly, use `zams sim circuit.sp --cmin 1f` or
`zams why convergence circuit.sp --cmin 1f`. This adds 1 fF from each named
electrical node to ground and changes the circuit. Look for `CMIN_ADDED` and
`provenance.cmin` in JSON. With `--verify-ngspice`, the reference deck adds
this capacitance to the effective `cshunt` value. The doctor never adds capacitance automatically.
Capacitors carry no DC current, so `op` and `dc` reject this option.

Before a Monte Carlo run, use `zams check scope circuit.sp --json` to see which
elements each draw changes. Select `--variation process`, `mismatch` or `both`
(the default), and use `--seed N` to repeat a probe. Global SPICE parameters
count as process draws and local draws as mismatch. The audit perturbs one
draw at a time at each sweep point without solving the circuit. For a source
with both a DC bias and a waveform, the audit uses the bias for `.op`, `.dc`
and `.ac`, and the waveform for `.tran`. A draw counts once if any declared
analysis uses it. A passing
probe confirms an element change, but cannot guarantee a nonzero spread in
a particular measurement. Check `summary.stat_scope` for counts and `checks`
for affected elements or failure reasons. Exit 1 flags silent draws, broken
sibling sharing or parallel copies sharing one mismatch draw through `m=`.

Run `zams check --erc circuit.sp --json` for all eight rules. For a DC deck
select `--rules floating_gate,level_shifter,bulk_diode`. The static checks
use DC connectivity, propagation of high levels through PMOS pull-ups and
passive nets, and the 0.3 V body junction limit. When rail voltages alone
cannot determine junction bias, ERC also tries an operating point. With
`.tran`, `bulk_diode` also checks bias at accepted transient steps.
With `--parasitics FILE`, ERC follows SPEF and DSPF resistors to device pins.

`level_shifter` and the default `slew` swing use ground-referenced source
highs. SIN and SFFM use offset plus absolute amplitude, EXP the higher
level and AM the upper envelope. Use `--vdd` to set the swing for a
specific domain or when a source has no finite high level.

The other five rules need a completed `.tran`. ERC limits transient steps to
half of `--t-min`. The three duration checks bracket changes on dense output
and return INCONCLUSIVE if the run is shorter than `--t-min`.
`dyn_highz` checks connectivity to a drive above `--g-min`.
For built-in MOS devices it checks drain-to-source conduction separately
from body junction leakage.
For NJF and PJF devices, `floating_gate` follows the drain–source connection
and `dyn_highz` tests the channel conductance at each sampled bias. If
`RD` or `RS` hides the internal bias and the selected net has no other
known drive, `dyn_highz` reports INCONCLUSIVE and names the JFET.
`dyn_dcpath` follows currents above `--i-min` between rails, including
through series voltage sources, controlled sources and transistor terminals.
Unavailable current data makes the path checks inconclusive unless a known
path already proves a violation.
`dyn_floatdcpath` checks for a high-impedance gate controlling a device on
such a path. `dyn_nodecap` checks capacitance at sampled biases, including
the terminal contributions of `C=`, `Q=` and `ddt` current laws. `slew`
checks rising and falling 10–90% transitions against the specified swing.
If an edge starts inside the band, returns through its entry threshold or
remains unfinished at the stop time, the observed duration is a lower
bound. It fails if it exceeds `--slew-max` and otherwise leaves the rule
inconclusive. If neither threshold is observed, ERC requires a monotone
excursion of at least 1% of the swing to distinguish a partial edge from
small bias ripple.
Use `--node out` to select a net for high impedance, capacitance and slew.
See [check help](cli-help.txt) for units and defaults.

Each rule has a binding check. The first violation per object includes its
time and a diagnostic with the source location. FAIL exits 1 and takes
priority over INCONCLUSIVE (exit 5). A missing trajectory leaves dynamic
checks inconclusive. An unresolved driven nonlinear peak on `sim --soa`
also stays inconclusive unless a sample proves an excess.

## Check signal-integrity masks

Save measured intervals as `si.json`, then run `zams check si si.json --json`.

```json
{"schema_version":1,"measurements":[
  {"name":"rx","metric":"eye_height","interval":[0.21,0.24],"mask":{"lower":0.2}},
  {"name":"line","metric":"tdr","interval":[48.5,51.2],"mask":{"lower":45,"upper":55}}
]}
```

The command grades supplied numbers and runs no simulation. Take eye values
from `zams wave eye` and widen each one to `[lo, hi]` by its tolerance.
Metrics are `passivity` (largest singular value), `tdr` and `zmask` in ohms,
`eye_height` in volts and `eye_width` in seconds. `name` defaults to the
metric and must be unique. An interval inside the inclusive mask passes. One
wholly outside fails (exit 1). One that straddles an edge is INCONCLUSIVE
(exit 5). Invalid files exit 3. Each JSON check reports the interval end with
the smallest margin. `summary.findings` retains the full intervals and masks.

### Grade a fitted channel

The same command can compute the intervals from a Touchstone file of 1 to 64 ports.

```json
{"schema_version":1,"channel":"link.s4p","thru":[2,1],"aggressors":[[2,3]],
 "bit_rate_hz":1e10,"rise_s":1e-11,"masks":{
  "il_nyquist_db":{"upper":6},"rl_db":[{"hz":2e9,"lower":10}],
  "xtalk_nyquist_db":{"upper":-30},"eye_height_v":{"lower":0.4}}}
```

`channel` is relative to the JSON file. `--channel FILE.sNp` overrides it and
is relative to the working directory. Port pairs are `[out,in]`, and `thru`
defaults to `[2,1]`. Give the rate as `bit_rate_hz` or `ui_s`. `limits` is an
alias for `masks`. A file can hold both `measurements` and a channel.

| Mask | Value |
| --- | --- |
| `il_nyquist_db`, `il_db` | Insertion loss of `thru` |
| `rl_nyquist_db`, `rl_db` | Return loss at the `thru` input |
| `xtalk_nyquist_db`, `xtalk_db` | Gain of each aggressor path, one check per path |
| `pulse_peak_v` | Largest value of the single-bit response |
| `eye_height_v` | That main cursor minus the magnitudes of all other cursors, spaced by one unit interval, and of every aggressor cursor |

The `_db` forms take an array of masks with `hz`. Frequencies must lie in the
measured band. Pulse and eye masks also require Nyquist in that band.
Voltages assume a 1 V incident step at matched ports, with a
linear edge of `rise_s`. Aggressors switch in step with the victim and are
sampled at its peak.

Each interval widens the model value by the fit error of its path. That error
is the largest deviation at any file frequency, or the -60 dB fit limit if
larger, relative to the RMS magnitude of that path. Loss at zero gain uses
the smallest normal positive double as a floor (about 6153 dB of loss).
Eye intervals include fit uncertainty for every summed cursor. The pole
envelopes bound the remaining model tail. The error between samples is
assumed no larger. Extrapolation outside the measured band and fit error
in the unsummed tail are outside this estimate. Unreadable, non-passive or
poorly fitted channels exit 3, as do unresolved peaks that exceed the
1,048,576-sample search budget.

## Waveforms

Start with [the RC example](netlists.md#standalone-rc-example). Windows are inclusive. `--run N` is zero-based.

| After `zams wave` | Result |
| --- | --- |
| `query out.zwf --probe 'v(out)' --start 1u --end 1u` | Sample rows, error on empty selection. `--format json` gives columns and rows |
| `zoom --wave-in out.zwf --probe 'v(out)' --start 0 --end 1u` | `samples,min,max`. An empty interval returns `0,,` |
| `find out.zwf --probe 'v(out)' --cross 0.5` | Crossings linearly interpolated between stored samples. For timing, prefer deck `.meas tran` (accepted solver steps) or record with `sim --wave-grid accepted` |
| `diff out.zwf ref.zwf --atol 1e-6 --rtol 0` | Equal grids required. Default tolerances zero. Explicit `--format json` adds crossing and spectral metrics |
| `diff out.zwf ref.zwf --align --ttol 10p --atol 1e-6` | Compare adaptive grids over their overlap. Fail unmatched crossings or shifts over 10 ps, even if amplitudes pass. |
| `export out.zwf --format raw --out out.raw` | Binary RAW per run. CSV also supported. FST needs a file and one run. Merge co-sim VCD/FST with `--events cosim.events` |
| `meas out.zwf --meas '.meas tran peak MAX v(out)'` | Evaluate on stored samples |
| `four tone.zwf --probe 'v(out)' --fundamental 1e6` | Last complete period |
| `fft tone.zwf --probe 'v(out)' --sample-rate 1e9` | Power-of-two block of uniform samples |
| `soa out.zwf --probe 'v(out)' --limit 1` | Absolute peak monitor JSON |
| `eye link.zwf --probe 'v(rx)' --ui 1e-9 --cdr pll` | NRZ eye and jitter JSON. Clock recovery needs at least 64 qualifying transitions |

Query and find default to run 0. Diff and CSV/RAW export default to all runs. Specify a run for multi-run meas, four, fft or soa. For diagnostics see [limits](limits.md).

`wave meas` evaluates `temper` in °C using the selected run's `temp` coordinate. Transient ZWF recordings preserve a specified temperature even for a single `.temp` or `.options temp=` value and across `.alter` runs. Recordings without a temperature coordinate use 27 °C.

`wave fft` checks each selected timestamp interval against the supplied positive sample rate in Hz. It rejects nonuniform spacing and mismatched rates before emitting bins. For adaptive traces, use `wave four` or record on a uniform print grid. Select a power of two between 2 and 2²⁴ samples. A flat trace or a nonfinite sample produces a diagnostic. The JSON `bins` array runs from signed DC through Nyquist with peak amplitudes and cosine-reference phases in degrees.

See [eye measurements and clock recovery](analyses.md#eye-measurements-and-clock-recovery) for phase, jitter, lock intervals and BER estimates.
