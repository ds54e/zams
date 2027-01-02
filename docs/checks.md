# Circuit checks and diagnostics

Use `zams check` to compare a run with reference data or enforce limits.
Use `zams why` to investigate a failed solve. With `--json`, read the
[status and exit code](cli.md#output-schemas-and-exits) before interpreting
individual findings.

## Check manifest v2

Save this as `cases.json` beside the [divider](../crates/zams-cli/examples/divider.sp) (without a checkout, fetch https://raw.githubusercontent.com/ds54e/zams/v0.83.0/crates/zams-cli/examples/divider.sp). Run `zams check --manifest cases.json --thread-set 1,4 --json`.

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

For worker comparisons, `--thread-set 1,4` requires identical CSV hashes. A smoke run without assertions is COMPLETED. A violated assertion or an unresolved measurement with a manifest bound is FAIL. An undecidable assertion or missing comparison evidence can produce INCONCLUSIVE. In JSON, each FAIL or INCONCLUSIVE case includes a `diagnostics` array. For a measurement violation, `failed_measurement` gives the name, value and applicable bounds or target and tolerance. For simulation errors inspect `zams why --netlist circuit.sp --live`. Static `why` alone can report findings and still exit 0.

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

### Audit statistical draws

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

### Electrical rule checks

Run `zams check --erc circuit.sp --json` for the eight default rules. For a DC deck
select `--rules floating_gate,level_shifter,bulk_diode`. The static checks
use DC connectivity, propagation of high levels through PMOS pull-ups and
passive nets, and the 0.3 V body junction limit. When rail voltages alone
cannot determine junction bias, ERC also tries an operating point. With
`.tran`, `bulk_diode` also checks bias at accepted transient steps.
With `--parasitics FILE`, ERC follows SPEF and DSPF resistors to device pins.

`level_shifter` uses ground-referenced source highs. SIN and SFFM use
offset plus absolute amplitude, EXP the higher level and AM the upper
envelope. For `slew`, either terminal may be grounded and a stack of DC
sources adds with the sign of each voltage drop. Positive logic uses
ground and the highest level among sources whose low is at least 0 V.
A waveform with a negative low uses its own low and high. For example,
a −1.2 V to 0 V signal crosses −1.08 V and −0.12 V, even alongside a
1.8 V supply.

`--vdd` sets the swing while preserving each drive's low reference. Use it
to select a positive supply domain or when a source has no finite high
level or a stack has multiple varying sources. ERC traces loads through
passive connections and transistor channels, stopping at ideal drives.
If a load has conflicting references, including separate positive and
negative DC rails, `slew` reports INCONCLUSIVE. With `--node`, the reported
`vdd` is the selected swing. Otherwise it is the largest swing.

For a PMOS receiver, `level_shifter` compares the highest voltage reachable
at either channel end with the lowest independent gate high.
A zero-volt meter preserves the supply net. This lets a
buffer track a switched supply while still checking a separate selector
leg. Ground and nonpositive DC biases are returns. A waveform can have
a zero or negative logic high.

Use `--rules pex_ports` for two opt-in static checks on SPICE subcircuits.
`disconnected_port` reports a port with only capacitors or no elements.
Voltage references in B, E and G expressions and in resistor and inductor
laws count as connections. The control pairs of E/G `POLY` sources also
count. For unknown devices, ERC counts positional terminals without
inferring paths between them.
`isolated_rail` checks any port, including signals like `VCTRL`, for extracted
fragments named `VCTRL.t2` or `VCTRL.n3` with no R/L/V path to a port, ground
or global. A MOS channel does not restore that path. ERC checks each reachable
definition once in its own scope. For a file containing only definitions,
each outer definition is an entry point. Repeat `--ignore-port 'test*'` with
case-insensitive local names (`*` and `?`) to waive both checks. Findings
describe connectivity in the supplied netlist and return exit 1.

The other five rules need a completed `.tran`. ERC limits transient steps to
half of `--t-min`. The three duration checks bracket changes on dense output
and return INCONCLUSIVE if the run is shorter than `--t-min`.
`dyn_highz` checks connectivity to a drive above `--g-min`.
For built-in MOS devices it checks drain-to-source conduction separately
from body junction leakage.
For a BJT base, it includes the effect of transistor gain on collector and
emitter resistance, including model access resistors. If a load is shared
with another BJT terminal and cannot be reduced independently, the base
check is INCONCLUSIVE unless another path establishes sufficient drive.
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
the terminal contributions of `C=`, `Q=` and `ddt` current laws. It refers
junction storage through access resistances to the external pins and
combines pins tied to the same net. Built-in BSIM4 devices also contribute
to the net pairs in `op --info captab`. `slew`
checks rising and falling 10–90% transitions against the specified swing.
Equality passes for `level_shifter`, `bulk_diode` and both `slew` bounds.
ERC retains the subtraction residual when comparing voltages and times.
Voltage limits also accept exact equality in the shortest round-trip
decimals, so a drop from 1.8 V to 1.4 V meets a 0.4 V limit. Slew bounds
allow half a unit in the last place at each interpolated crossing time.
If an edge starts inside the band, returns through its entry threshold or
remains unfinished at the stop time, the observed duration is a lower
bound. It fails if it exceeds `--slew-max` and otherwise leaves the rule
inconclusive. If neither threshold is observed, ERC requires an excursion
of at least 1% of the swing to distinguish a partial edge from small bias
ripple. ERC starts an inferred edge at the last sample within `vntol` of
the initial voltage before departure. Small steps accumulate because the
initial voltage stays fixed. A reversal requires a drop from the running
peak or a rise from the running minimum greater than `vntol`. ERC ends the
preceding edge at its last advance of more than `vntol` and starts the
return edge at the last sample within `vntol` of the peak or minimum.
This excludes a noisy hold at the turn from both durations.
Use `--node out` to select a net for high impedance, capacitance and slew.
See [check help](cli-help.txt) for units and defaults.

Each rule has a binding check. The first violation per object includes its
time and a diagnostic with the source location. FAIL exits 1 and takes
priority over INCONCLUSIVE (exit 5). A missing trajectory leaves dynamic
checks inconclusive. An unresolved driven nonlinear peak on `sim --soa`
also stays inconclusive unless a sample proves an excess.

## HSPICE and LTspice compatibility

Use [`zams compat DECK`](netlists.md#deck-compatibility) before running
a deck. The detected dialect determines which checks apply.

### HSPICE

HSPICE accepts single-quoted expressions, `temper`, E-source `vol=`,
G-source `cur=`, POLY and `.alter`. Linear E and G sources may include the
`VCVS` and `VCCS` keywords, respectively. In detected HSPICE decks, `GND!`
and `GROUND` also name node zero. A formal subcircuit pin shadows the
matching alias throughout that cell, including cards read from files. For example,
with `.subckt load p gnd!` and `X1 out bias load`, `gnd!` connects to
`bias` and `ground` still denotes zero. Use `zams compat DECK` to validate
`.data` tables, `sweep monte=N` and `sweep optimize=opt1` before a direct run.
The `accurate` preset supplies
`reltol=1e-5 abstol=1e-13 vntol=1e-7` unless explicitly set. Output
controls `post`, `probe` and `ingold` retain the selected Zams output format.

A `.data` table applies only to the analysis that references it. For
example, `.dc data=cases` supplies rows to `zams dc`, `zams sens` in DC
mode and `zams mismatch dc`. It leaves the nominal parameters and temperature
in place for `zams op`, HB, RF and pole-zero analyses. If a parameter
exists only in the DC table, `zams op` exits with code 3 when the circuit
needs it. Define a nominal value with `.param` or use `zams dc` to run
the rows. `zams sens --analysis noise` uses the table on the `.noise` card.

Use a single step/stop pair for `.tran`. Zams rejects increasing multi-interval
schedules and warns when symbolic values may specify a second interval.

HSPICE truncates the exponent of `pow` and preserves the base sign in `pwr`.
In `.param`, `.params` and `.func`, Zams rejects a fractional literal
exponent for `pow` and a negative literal base for `pwr`. A symbolic
exponent or base, respectively, triggers a warning during simulation and
an unsupported card in `compat`. These checks exclude model values,
subcircuit defaults, instance parameters and E/G laws.
Supply plaintext without `.protect` or `.unprotect` markers.

### LTspice

LTspice supports parameter list steps, measurements, coupled coils,
`Q=` and `flux=` laws with `x` denoting capacitor voltage or winding current.
On C, L and V, `Rser` adds a series resistor. `Rpar` and `Cpar` shunt the
external terminals. `plotwinsize=0` requests uncompressed samples.

Independent voltage and current sources accept `SINE(...)` as an alias
for `SIN(...)`, as in `V1 in 0 SINE(0 1 1k) AC 1`. Both accept two to six
parameters. The optional LTspice cycle count is unsupported.

Nodes with the `$G_` prefix are global throughout an LTspice deck.
Explicit declarations such as `.global $G_VCC` are also accepted.
Write absolute PWL times both inline and in waveform files. Zams rejects
relative `+` times. In device laws use `abs(x)**y` for LTspice `pwr(x,y)`
and `!(x>0.5)` for logical negation.

For decks detected as LTspice, `compat` checks B-sources, `.func` bodies
and `R=`, `Q=` and `flux=` laws. It flags `^` because LTspice uses Boolean
XOR and Zams uses exponentiation. It also flags ambiguous `if(x,a,b)`
conditions. Write `if(x>0.5,a,b)` to preserve the LTspice
threshold when running with Zams, which tests for a nonzero condition.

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
linear edge of `rise_s`. Each path's voltage and fit uncertainty scale by
`sqrt(Zout/Zin)` using its port references. Loss and crosstalk in dB use
the scattering parameters directly. Aggressors switch in step with the
victim and are sampled at its peak.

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
