# CLI reference

## Install

Linux builds (`x86_64`, `aarch64`) require `glibc 2.28+` (Ubuntu 20.04+, Debian 10+, RHEL 8+, or AlmaLinux 8+). The installer verifies SHA-256 before extraction. `ZAMS_INSTALL_DIR` defaults to `$HOME/.local/bin`.

```bash
(
  set -euo pipefail
  tmp=$(mktemp -d)
  trap 'rm -rf -- "$tmp"' EXIT
  bin_dir="${ZAMS_INSTALL_DIR:-$HOME/.local/bin}"
  tag=v0.84.0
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

- On Windows (`x86_64`), get `zams-v0.84.0-windows-x86_64.zip` and `SHA256SUMS` from [GitHub Releases](https://github.com/ds54e/zams/releases/tag/v0.84.0). Verify with `Get-FileHash`, extract `zams.exe` and add its folder to `PATH`.
- On Apple silicon, verify `zams-<tag>-macos-aarch64.tar.gz` (CLI only) against `SHA256SUMS` with `shasum -a 256` before extracting `zams`.
- Build from source with `git clone --branch v0.84.0 https://github.com/ds54e/zams && cd zams && cargo install --locked --path crates/zams-cli`.
- In GitHub Actions use [setup-zams](../.github/actions/setup-zams/action.yml) with `version: v0.84.0`.

## Do this first

```sh
zams --version
zams demo --json
zams my_circuit.sp
zams my_circuit.sp -o out.zwf   # .tran deck, no --probe needed
zams sim --help
```

Expect `zams 0.84.0` and a 1 V divider. Use `zams my_circuit.sp --json` for JSON output. For `sim --wave-out` or `--verify-ngspice`, select signals via `--probe 'v(out)'`, `.print`, `.save` or `.probe`. `.meas` alone selects none. Check the command and mode first, for example `zams mismatch dc --help`. Offline, look up the matching section of the [help transcript](cli-help.txt).

The default worker count is 1. Use `--threads N` for one run and `--jobs N` for independent jobs. Counts range from 1 to 256. With `auto`, Zams uses up to 8 CPUs. Pass `--thread-set 1,4,8` to compare worker counts with `cert` or `check`.

Single-analysis commands accept a positive integer in an ngspice `.control` line such as `set num_threads=4` and keep the CLI worker budget. Batch execution applies the setting up to the available CPU count.

The preset selects the step policy. Changing `--reduced-newton` leaves the step policy unchanged. Keep both settings when restarting.

<a id="23-primary-commands"></a>
<a id="26-primary-commands"></a>

## 33 primary commands

| Task | Commands and selectors | Contract |
| --- | --- | --- |
| Verify installation | `demo` | In-memory divider and RC |
| Bias and time | `op`, `dc` (`--tf`, `--gm-id`), `sim` (`--soa`) | [Deck syntax and outputs](netlists.md) |
| Re-simulate an ECO | `delta` | [Verified transient partition reuse](#sizing-edits-and-rpc) |
| Linearize and drive | `ac` (`--xf`, `--pz`), `noise`, `stb`, `rf`, `pss` (`--pac`, `--pnoise`), `hb`, `sp` | [Linear analyses](analyses.md#linear-analyses) and [RF](rf.md#rf) |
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
| Diagnose and compare | `compat`, `why`, `check` | [Dialect compatibility](netlists.md#deck-compatibility), static inspection, live solve, [reference comparison](checks.md#check-manifest-v2) |
| Certify repeatability | `cert` | [Bit-exact transient replay](#certify-transient-repeatability) |
| Process recordings | `wave` | [Offline queries](#waveforms) |
| Manage models and RC | `pdk install/rollback/doctor/inspect/compile/check-bin/rc` | [Model inputs](pdk.md) |

For Liberty characterization, `zams char --liberty cells.toml --out cells.lib`
accepts static CMOS `.subckt` definitions selected by `subckt` or `subckts`.
Use `[[corners]]` for separate PVT libraries. See the [three-corner example](../crates/zams-cli/tests/characterize_subckt/library.toml).

For rare-event yield checks, use `yield`. Use `fork campaign` for alternative parameter values at a saved time, `fork tree` to branch at several times, or `fork zoom` to inspect a shorter interval. For model reduction, use `pdk rc` with `--method prima` or `--method pod-deim`.

Select one slash-separated mode. Most analyses accept `--netlist FILE`. Quote probes such as `'v(out),i(Vin)'` to protect parentheses. Direct `zams circuit.sp` runs the deck analyses in order. Use `zams -b -r plots.raw circuit.sp` for batch output.

See the [current CLI and JSON reference](contract.md) and [agent JSON contracts](schemas.md) for `zams wave summary FILE.zwf --json` and `zams why DECK --live --json`.

For [AC design gradients](sensitivity.md#design-sensitivities), `sens --design` accepts `--analysis ac --source Vin`. The deck's AC phasors still determine the excitation. For waveform comparisons across corners, `zams study --help` lists the required `equiv --pvt` tolerances.

## Floating passive nodes

By default, `sim` and positive-frequency `ac` can start unobserved R/C
islands and insulated MOS inputs with no conductive reference. The same
choice applies separately to each `.tran` and `.ac` card in a batch deck.
Standalone `wave four --netlist` and `wave fft --netlist` use the same
transient startup policy as batch `.four`. Use `--strict-dc-float` on any
of these commands or the deck invocation to require a conductive reference.
An AC grid containing zero, DC operating points and sweeps, pole-zero,
harmonic balance and periodic steady state retain the conductive check.

Each resistively connected component starts at a common potential with
its net charge set to the sum of its terminal charges at zero bias. For
linear capacitors this is zero. Capacitive coupling between unused inputs
keeps a separate charge constraint for each input. A gate can control a
conducting channel, so Zams solves the charge constraints and channel
currents together and checks the resulting DC operating point. An island
needs a capacitive path to a reference. When only inter-pin capacitors
are explicit, or the net joins only gates, positive gate capacitance can
provide that reference.
Signed capacitance must give a positive definite projected matrix. The
solver adds no shunt conductance. Transient steps retain the individual
resistor drops and capacitor charges.

MOS1 gates qualify with charge-based storage. BSIM3 requires `nqsmod=0`.
The Berkeley BSIM4 adapter requires `trnqsmod=0` with gate current and
gate resistance disabled. Non-quasi-static models carry part of the gate
charge through a relaxation current.

Other active terminals, a source or its control pins, an initial condition or
a nodeset on the island disqualify it. In AC, an explicit probe or `.save`
on either terminal also disqualifies the island. In a transient, `--probe`,
`.save`, `.meas tran` and `.four` select outputs without changing the initial
charge law. With `cx`, `--probe` and `.save` leave the accepted trajectory
unchanged. Wildcard and implicit save-all output keep every RAW column.
The startup diagnostic names a floating node and reports the charge
assumption.

Use `zams why --netlist FILE` to see the structural DC witness together
with the startup explanation. The automatic live audit, `--analysis dc` and
`--analysis jump` check conductive startup. Use `--analysis tran --live`
to exercise transient closure, or add `--strict-dc-float` to disable it.

## Certify transient repeatability

```sh
zams cert circuit.sp --probe out --preset ax --thread-set 1,4 --out proof.json
zams cert circuit.sp --verify proof.json --json
```

Choose `cx` (default) or `ax` for `cert`. For one transient run, D0 compares two independent single-worker solves.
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

For `fom ldo`, a grounded supply can use either terminal order.
`Vin in 0 2` and `Vin 0 in -2` give the same quiescent current, line
regulation and dropout voltage. Derivatives with respect to the source
parameter follow the signed value on the card.

`fom comparator` and `fom sram` use only the MOS1 channel. They require
nominal `JS = 0` and `IS ≤ 1e-14 A`. At operating temperature each junction's
saturation current must be at most 0.01% of the device's channel current
with the full supply across both gate–source and drain–source.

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

The WCD search checks the point opposite each candidate across the process
mean. If it crosses the limit, Zams searches that side for a closer boundary
and checks the new candidate in turn. A failed opposite-tail probe, a search
that cannot reduce the distance, or another crossing after 16 refinements
returns an error.
Other disconnected failure regions can still escape this local search.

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

`session.load_deck` expands `.func` and selects `.if` branches. Root parameter
overrides can change the selected branch on each request. Conditions inside
subcircuits must be constant. RPC ignores `.print`, `.save`, `.probe`, `.meas`,
`.measure`, `.plot` and `.width`, including their continuations. Select the
analysis with `sim.run` or the objective with `sens.gradient`.

Includes, native model loading, `.control`, behavioral B sources, E/G value
expressions, behavioral resistors and K couplings are unsupported in RPC
(`-32005`). A malformed deck returns `-32003`.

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
MOS device, a BJT, JFET, inductor, static controlled or behavioral source,
an `.ic` or `.nodeset` hint, or a `reltol`, `abstol` or `vntol`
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

For `sim`, `cx` has the tightest settings, followed by `ax`. The `mx` and `vx` presets share tolerance defaults. When `.tran` omits TMAX, both use TSTEP to compute the scaled step ceiling. An explicit TMAX sets a hard ceiling in `vx`. Use `cx` as the reference when qualifying a faster preset. Transient device latency (TRAL) can reuse earlier device evaluations.

| Transient preset | Defaults | Use |
| --- | --- | --- |
| `--preset cx` or omitted | Keep the full deck. Use the deck method or trap and default to `reltol=1e-4`. Folding, TICER, TRAL and reduced Newton are off | Establish a reference trajectory |
| `--preset ax` | Prune unobserved zero-current capacitor stubs, fold parallel devices and use reduced Newton. TRAL off | Check timing at the deck tolerances |
| `--preset mx` | Add liberal LTE, a default `reltol=2.5e-4`, 10 GHz TICER and certified TRAL where supported | Screen functionality, then verify critical edges with `ax` or `cx` |
| `--preset vx` | Honor explicit TMAX and use the `mx` tolerances and RC settings with reduced Newton and solver-managed OSDI dormancy. TRAL off | Evaluate clocked arrays and mostly idle logic |

With `rshunt`, positive `cshunt` or positive `--cmin`, the simulator keeps every named node for its shunt. It skips floating capacitor stub pruning, MiM capacitor folding and inline TICER. A zero value for `cshunt` or `--cmin` has no effect.

Use `zams sim --netlist deck.sp --preset vx` or `zams deck.sp --preset vx` for a deterministic transient. A qualified BSIM4 or PSP103 device can sleep when every terminal and private voltage moves by at most 250 µV between accepted steps. During Newton iteration the voltages must stay within 125 µV of the native linearization. The solver predicts current and charge separately and balances electrical currents and charge transfers on the bulk or implicit ground return. A private block can reuse its factors only for the same Jacobian, integration coefficient and passive stamp.

- With standard OpenVAF libraries, the solver skips sleeping devices and evaluates the remaining devices in descriptor order. It packs them into batches when the library supports batch evaluation.
- With a batch SIMD BSIM4 adapter that provides the MX hot path, `vx` also requests the native `mx` bypass threshold of 100 µV. Active devices retain native fast residuals and fused stamping where supported. A native prediction cannot seed another solver tangent. Batches that sleep entirely skip the native call. Savings on partially active batches depend on the adapter and circuit.

A voltage excursion wakes the device. Failed contraction and current-balance checks wake devices that write to failing rows, including private rows. A rejected step discards speculative tangents. A cold stage retry evaluates all devices. Use `--profile` to distinguish solver skips (`dormant_evals`) and wakes (`wake_events`) from native bypass hits (`in_c_bypass_hits`). Qualify switching thresholds and floating-node voltages against `cx` before relying on this approximation.

`vx` requires TRAL to stay off. It excludes transient noise, checkpoint and incremental runs, clock windows and analysis snapshots. Other devices use their usual native evaluation.

With adaptive reduced Newton and no noise, `mx` scales the step ceiling by six. It supports certified TRAL on planar BSIM4 and leaves TRAL off when the native bypass handles SKY130 or mixed OSDI devices. Its chord depth is 2 with `bsim4_ecl` devices and 1 otherwise. Explicit flags take precedence.

Choose an error budget with `--errpreset conservative|moderate|liberal`. Zams resolves each scalar independently. A scalar on the command line wins, followed by a deck `.options` value, an explicit error budget, the preset default and the base default. The three budgets supply relative tolerances of `1e-5`, `1e-4` and `2.5e-4`. See [charge tolerance](limits.md#transient-charge-tolerance).

Use `zams why deck.sp --analysis tran --preset ax` to identify pruned nodes, their neighbors and capacitor names. Strict DC checks inspect the original circuit. Saving all nodes, shunts, noise, mismatch and initial conditions can prevent pruning.

Run `zams help expert` for the four expert options. Each sets `resolved_policy.customized` to true. Use `--reduced-newton off|on` independently of step control. The default is off with cx and on with ax, mx and vx. With `--tral on`, Zams certifies reused evaluations. Checkpoints and incremental prefixes bind the effective policy through `SOLVPOL2`. Regenerate older checkpoints before restarting.

For eligible unobserved passive RC blocks, `mx` can evolve a certified block Lanczos model in modal coordinates. A probe on an interior node keeps that block in physical coordinates. Select probes before starting the transient and keep them consistent on restart. Recheck critical edges with `ax`. See the [five-conversion comparison](benchmarks.md#v0670-sky130-11-bit-sar-adc).

For sparse Newton solves, `--sparse-lu-mode cross-stage` reuses pivots by default. Choose `full` to factor each stage or `stale-lu-gmres` to try the last LU as a GMRES preconditioner. With `--json`, `stale-lu-gmres` reports LU and GMRES counts. Eligible runs can use [parallel clock windows](#parallel-clock-windows).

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

This example records the accepted steps of eight periods. Dense print samples, off-grid clock stops or unsupported histories can require a serial run. Omit `--clock-period` when using `--actimes`, `--stbtimes`, `--incremental`, `--restart`, `--save-state` or `--flight-record`.

## Output schemas and exits

Use `--json` for [zams.result/3 and the exit table](contract.md#exit-codes).
The document includes structured diagnostics on failure. Read the ordered
columns and rows under `runs[].table`. Repeat `-o` on a deck for complete
files, for example `-o out.zwf -o out.json`. Stdout tables show up to 20 rows.
[OpenSTA path checks](sta-paths.md) report timing separately from agreement.

### Inspect a failed solve

Use `--forensics-out failure.json` with `sim`, `op` or `dc` to record the first
failed solve in deck order. The CLI writes a separate `zams.forensics/1`
document and preserves the simulation error. Successful solves leave the file
alone. The `threads` field points to `solver_threads=N` on stderr so the same
failure has identical JSON bytes across worker counts. With `--json`, the
command's worker budget also appears in `provenance.threads` on stdout.

With both flags, a successful run includes the last DC audit in
`summary.dc_attempts`. DC failure files include `dc_attempts` at the top level.
Each entry identifies the attempt stage, iteration count, temporary shunt
type and conductance in siemens, and the separate junction Gmin. Rank probes
include the block size, reciprocal condition estimate, threshold, cut checks
and representative row and column. A rejected probe may precede a successful
retry. The `Accepted` entry records the final shunt after release.

The report gives the phase, exit reason, failing stage time `t`, last accepted
time `t_accepted` and attempted interval `dt` in seconds. A stage can fall
inside the interval. It includes the step counts, Newton iterations in the
last attempt, integration method, DC stage, limiting, clamps and breakpoint.
The five largest signed equation residuals are ordered by decreasing magnitude,
then increasing zero-based equation index. Each row includes the node or
branch name, Newton correction `dx` and magnitude divided by the row's absolute
tolerance. Unavailable corrections and nonfinite numbers appear as `null`.

For a single transient, add `--checkpoint-on-failure last.ckp`. Zams keeps
one accepted snapshot with its measurement history. Resume with
`--restart last.ckp` on the same deck and settings. The first new step starts
at the saved endpoint. A DC or first-step failure leaves the checkpoint path
untouched and reports the reason on stderr and in the JSON. Use separate paths
for the report, input deck, restart image and any other outputs. Omit clock
windows, incremental mode and AC or stability snapshots with these flags.

## Checks and diagnostics

- <a id="check-manifest-v2"></a> [Compare measurements and golden CSVs with a v2 manifest](checks.md#check-manifest-v2).
- <a id="diagnose-convergence-and-check-electrical-rules"></a> [Diagnose convergence, audit statistical draws and check electrical rules](checks.md#diagnose-convergence-and-check-electrical-rules).
- <a id="check-signal-integrity-masks"></a> [Check signal-integrity masks](checks.md#check-signal-integrity-masks) or <a id="grade-a-fitted-channel"></a> [grade a fitted channel](checks.md#grade-a-fitted-channel).

## Waveforms

Start with [the RC example](netlists.md#standalone-rc-example). Windows are inclusive. `--run N` is zero-based.

| After `zams wave` | Result |
| --- | --- |
| `query out.zwf --probe 'v(out)' --start 1u --end 1u` | Sample rows, error on empty selection. `--json` gives columns and rows |
| `zoom --wave-in out.zwf --probe 'v(out)' --start 0 --end 1u` | `samples,min,max`. An empty interval returns `0,,` |
| `find out.zwf --probe 'v(out)' --cross 0.5` | Crossings linearly interpolated between stored samples. For timing, prefer deck `.meas tran` (accepted solver steps) or record with `sim --wave-grid accepted` |
| `diff out.zwf ref.zwf --atol 1e-6 --rtol 0` | Equal grids required. Default tolerances zero. Explicit `--json` adds crossing and spectral metrics |
| `diff out.zwf ref.zwf --align --ttol 10p --atol 1e-6` | Compare adaptive grids over their overlap. Fail unmatched crossings or shifts over 10 ps, even if amplitudes pass. |
| `export out.zwf --format raw --out out.raw` | Binary RAW per run. CSV also supported. FST needs a file and one run. Merge co-sim VCD/FST with `--events cosim.events` |
| `meas out.zwf --meas '.meas tran peak MAX v(out)'` | Evaluate on stored samples |
| `four tone.zwf --probe 'v(out)' --fundamental 1e6` | Last complete period |
| `fft tone.zwf --probe 'v(out)' --sample-rate 1e9` | Power-of-two block of uniform samples |
| `soa out.zwf --probe 'v(out)' --limit 1` | Absolute peak monitor JSON |
| `eye link.zwf --probe 'v(rx)' --ui 1e-9 --cdr pll` | NRZ eye and jitter JSON. Clock recovery needs at least 64 qualifying transitions |

Query and find default to run 0. Diff and CSV/RAW export default to all runs. Specify a run for multi-run meas, four, fft or soa. For diagnostics see [limits](limits.md).

Aligned diff keeps the before and after samples at each instantaneous
change in adaptive co-simulation and accepted-step recordings. It compares
equal-time rows in order and interpolates only between distinct times.
The timing window includes both sides of a jump at either boundary.

Aligned diff uses the midpoint of the combined swing for each probe and run.
It skips automatic crossings when the swing spans at most 16 floating-point
steps at the largest absolute amplitude in the overlap. Amplitude checks
still apply. Use `--cross` to request a specific level even on a quiet node.

`wave meas` evaluates `temper` in °C using the selected run's `temp` coordinate. Transient ZWF recordings preserve a specified temperature even for a single `.temp` or `.options temp=` value and across `.alter` runs. Recordings without a temperature coordinate use 27 °C.

For a transient deck, `wave fft --netlist` checks for folding from nonlinear mixing, behavioral sources, switches and pulse or PWL edges. It compares the requested harmonics with a dense Fourier projection on the same accepted steps. If they disagree, it reports amplitudes, phases and THD from the dense projection.

For a recording, `wave fft` checks each selected timestamp interval against the supplied positive sample rate in Hz. It rejects nonuniform spacing and mismatched rates before emitting bins. For adaptive traces, use `wave four` or record on a uniform print grid. Select a power of two between 2 and 2²⁴ samples. A flat trace or a nonfinite sample produces a diagnostic. The JSON `bins` array runs from signed DC through Nyquist with peak amplitudes and cosine-reference phases in degrees.

See [eye measurements and clock recovery](analyses.md#eye-measurements-and-clock-recovery) for phase, jitter, lock intervals and BER estimates.
