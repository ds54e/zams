# Cell characterization

From the example directory, run the [eleven-cell library](cell.toml)
or the [three-state pad](pad.toml).

```sh
zams char --liberty cell.toml --out cell.lib --threads 8
zams char --ibis pad.toml --out pad.ibs --json
```

Use a TOML file with one assignment per line, double-quoted names and
single-line arrays. Set `cell = "INV"` to characterize one inverter. Set
`cells` instead for a library. Unknown keys and duplicate grid points fail.

| Field | Default and meaning |
| --- | --- |
| `vdd` | 1 V nominal supply |
| `slews_ps` | [20, 40] for Liberty, [40] for IBIS, which takes one slew |
| `loads_ff` | [5, 15, 30] external Liberty loads in fF |
| `lo`, `hi`, `derate` | 0.2, 0.8 and 1. The input ramp lasts slew × derate / (hi − lo). Delay uses the last 50% crossings. |
| `max_step_ps`, `settle_ps` | 1 ps maximum step, 600 ps settling time. Short ramps tighten the step. |
| `vdd_min`, `vdd_max` | IBIS rails default to 90% and 110% of nominal. |
| `c_comp_pf` | 1 pF shunt in the IBIS pad simulation and model |
| `bias_v` | Optional IBIS voltage array spanning −Vmax through 2 × Vmax. The default has 100 equally spaced rows. |
| `netlist` | Optional SPICE deck or cell library path relative to the spec. The default uses built-in MOS1 cells. |

For a library of static CMOS `.subckt` definitions without top-level devices,
select `subckt` or `subckts` for `--liberty`. Add a `[[corners]]` table per
PVT point, with `name`, `vdd`, `temp_c` and optional `model` and `section`.
For `--out std.lib` and a corner named `SS`, the output is `std.SS.lib`.
See the [three-corner library](../tests/characterize_subckt/library.toml).

To use a PDK, prepare a [trusted deck](../../../docs/pdk.md) with one top-level cell
instance, power terminal `vdd`, ground `0` and the pins below. Leave supply,
input stimuli, ammeter, fixture and external loads to the command. Use the
cell name to select the function and pin contract. For example, an inverter
wrapper can instantiate `X1 a y vdd 0 my_inv`. Set `cell = "INV"` and
`netlist = "wrapper.sp"` in the same spec. Include model cards and a
single process and temperature point in the wrapper. Liberty records the
operating temperature in `nom_temperature`. IBIS repeats that temperature
in all three columns of `[Temperature Range]` because the voltage sweep
uses one temperature. The source is the named corner's `temp_c` or the
deck's `.temp` or `.options temp`. The default is 27 °C, including for
built-in cells.

| Cell | Inputs | Output |
| --- | --- | --- |
| INV, BUF | a | y |
| NAND2, NOR2, XOR2 | a, b | y |
| AOI21, OAI21 | a, b, c | y |
| MUX2 | a, b, s (high selects b) | y |
| DFF, LATCH | d, clk (rising edge or active high) | q |
| PAD | a, en (active high) | y |

Liberty uses ns, pF, mA and nW. Internal energies are pJ. The rail energy
meter subtracts VDD leakage over the measurement window and the rising
load charge times VDD. Combinational static power includes the input
sources. DFF and LATCH leakage reports VDD power for each reachable
combination of data, clock and stored bit `iq`. A clock pulse selects the
stored bit before the final DC solve. If direct Newton fails, Zams first
lets the stored charge relax at the final input voltages. Both the transient
and the unshunted DC solution must give Q within 1% of the requested rail.

Setup and hold use the largest load and a data-slew by clock-slew grid.
DFF and PAD transients use Gear2 for both built-in cells and supplied
netlists. DFF charge error control uses the charge corresponding to the
absolute voltage tolerance on the 1 fF leakage load as its floor. DFF setup
and hold runs limit the step to 1/40 of the shorter physical ramp.
For a DFF, Zams connects the load directly to Q and computes the load
current from the slope of the voltage waveform at each accepted step.
LATCH includes clock-to-Q timing and a positive-unate data-to-Q arc
measured with the clock high.

Each input capacitance is the mean leakage-corrected charge in the
direction of the input transition divided by VDD. Timing arcs contribute
both half-swings across all grid points and conditions. Each half-swing
subtracts the integral of the linear interpolation between the two static
input currents during the ramp. For DFF data and PAD enable, a separate
rising edge uses the smallest slew and load.

For positive loads, Zams trims the settled CCS tail so OpenSTA can invert
the last voltage segment after rounding to single precision. The trapezoidal
integral of the published current must still agree with the load capacitance
times the measured voltage change within 1%.

IBIS uses a common time origin for rising and falling edges into 50 ohms
to each rail. At each supply corner, the disabled pad current magnitude
must be at most 1% of the corresponding enabled drive for both data states
at 25%, 50% and 75% of VDD.
The validator runs before publication when available. Add
`--strict-external-check` to require OpenSTA 3.1.0 (`sta` or `opensta`) or
`ibischk5` on PATH. A validator error or warning leaves the previous file intact.

Use `--cold` to rebuild every point. With `--json`, Zams writes a
`zams.result/3` report to stdout. Read `summary.fallback_builds` for the
fallback build count and `summary.external_check` for the validator status.
Add `--audit` for full precision measurements
in SI units. Liberty `raw` columns are slew, load, reference time, delay,
transition, internal energy, rail energy, leakage energy, output voltage
change, C1, C2 and input charge. The `pin_charges` array reports the charge
in coulombs for each published scalar input capacitance. Standard cells use
the mean charge. Macros use the maximum measured capacitance multiplied by
the input pin's supply voltage. Output and meter
arrays alternate time and sample. IBIS bias rows contain the pulldown, pullup, ground clamp and
power clamp currents per corner. Waveform arrays alternate time and voltage.

## Conditional input power and macros

The input pin's rise and fall tables contain signed supply energy for
transitions that leave the output unchanged. Each condition fixes the
other inputs and, for storage cells, the stored bit. PAD enable transitions
are reported as `not_characterized`. A DFF clock rise that captures new
data has zero input energy because the output arc accounts for it.

For DFF and LATCH clock arcs, the data edge occurs at three stimulus
periods and capture normally occurs at four. The output trace starts at
2.25 periods to check for early transitions. Input charge, supply energy
and load charge integrals start half a period before capture, normally
at 3.5 periods.

To estimate the energy from a slow data-edge tail, Zams multiplies the
residual rail power at the integration boundary by half a period. The
nominal limit is the larger of 0.01 fJ and 0.5% of the absolute clock
rail energy after leakage subtraction. If the estimate exceeds this limit,
Zams keeps the data edge fixed and delays capture and the integration
boundary together by one, four, then sixteen settling windows. A retry
must bring the estimate within 0.01 fJ. Otherwise the point is inconclusive.

For passive tables the half spread between extreme loads plus the change
at 1.5 times the settling window must fit in 3% of the larger of absolute
energy and 2% of input capacitance times supply voltage squared. A failed
point is retried once at half step.

Try the [two-supply inverter](macro/cell.toml) from this directory.

```sh
zams char --liberty macro/cell.toml --out macro.lib --strict-external-check
echo '{"slew_ps":30,"load_ff":15,"arrival_ps":2}' > point.json
zams char --liberty macro/cell.toml --out macro.lib --sta-context point.json --json --audit
```

Put the netlist, time grid and optional limits before the single `[macro]`
section. Use SPICE ground 0. The Liberty ground name is vss. The first
supply sets nominal voltage. List supplies as `name:volts` and signal pins
as `name:input:supply` or `name:output:supply`. State strings give one bit
per input in declaration order. For a supply-only deck omit pins, states
and arcs. A transition pair such as `a:y:01` starts with a low, holds the
second input high, and measures both directions. Declare both endpoints.
Use a complete truth table for timing since Zams derives output functions
from DC levels. Each input and starting state selects one output. An
unchanged output selects a passive table. Dynamic energy sums all rails
and is attributed to the characterized pin's supply.

For each macro input, Liberty reports the largest leakage-corrected charge
divided by the pin's supply voltage across the sampled edges. For an input
without arcs, Zams ramps the pin in both directions at each specified slew
for every pair of declared states differing only at that pin. These runs
add no output load or timing and power tables. If no such pair exists,
Zams omits the capacitance and warns which pin lacks a measurement.

Each DC state reports rail watts, total supply watts and separate input
watts. Set `nom_temperature` in Celsius to override the deck temperature.
Zams applies the override before evaluating resistor temperature
coefficients and `temper` expressions for both DC and timing runs.
Macro `gmin` defaults to 1e-12 S. A second solve uses one tenth of that
value. A change above 1% makes the measurement inconclusive.

OpenSTA 3.1.0 reads the final Liberty bytes. For each declared transition
pair it checks power at 0.1 transitions/ns and 50% duty, and checks both
delays and output slews on switching arcs. The default probe uses the
smallest grid coordinates. A context selects one in-range point for all
arcs and requires OpenSTA. To extract one from a trusted design, run
`scripts/sta_macro.sh macro.lib top.v top.sdc top u/a u/y > point.json`
from the repository root. The script executes the SDC in OpenSTA.
Use `scripts/check_char.sh /path/to/zams --macro` to compare cold and warm
Liberty bytes and binary64 readings at 1, 4, 12 and 20 workers.

Optional top-level limits are `max_leakage_w`, `max_hidden_j` and
`min_slack_ps`. Zams checks `max_hidden_j` on both directions of every
declared pair whose output stays unchanged. If no such pair appears in
`arcs`, requesting this limit exits 3. For slack, declare a switching
pair and include `required_ps` in the context. Slack
equals required time minus input arrival and arc delay. A definite
violation exits 1. An interval crossing a limit exits 5. Invalid input
exits 3, a failed solve or rejected library exits 4, and publication
failure exits 6. Failed checks preserve the previous library.

## Verify timing views

Use a trusted, self-contained combinational `netlist` with at least two
positive values on each axis. A flat MOS1 deck with `level=1` and explicit
`tox` uses Meyer capacitance in both simulators. The built-in cells use a
different charge model. Keep the grid close enough for interpolation at
the center of every rectangle to meet the same limits as grid points.

```sh
zams char --verify-views inv.toml --views views --out report.json --tick 10fs
```

With a new directory, Zams characterizes 100%, 95% and 90% of nominal VDD
separately. After verification it saves `cell-100.lib`, `cell-100.sv` and
the corresponding 95 and 90 files. An existing directory selects those
six files as inputs for a fresh check. Omit `--views` to generate and test
private copies. Only use trusted files. Verification runs the deck with
ngspice and executes the SV with Icarus (`iverilog` and `vvp`).

Each rail runs in its own OpenSTA process. The gate checks pin contracts
and truth tables, then compares ngspice, OpenSTA and SV in all three pairs
for every sensitized input, condition and output edge. Report keys list
cell, input, condition, edge, slew, load and supply in that order. The
condition is empty for an unconditional arc. Limits are 1% of the first
view for delay and slew, 0.1 ps for their changes from nominal, and 2% for
mean input capacitance against ngspice. SV input capacitance is `N/A`.
The SV model fits a delayed Thevenin step and resistance per load and
input slew. The Icarus testbench reads the packed Norton contribution
from `portable_norton.sv`. Its crossing helper uses `$ln` to solve the
loaded exponential step at each voltage threshold and `$ceil` to round
each crossing up to the 10 fs grid. It does not step through the waveform
at 10 fs intervals. Each probe starts from an initialized state.

The report's `ccs` status covers the nominal rail only
(`"ccs_rail":"nominal"`). At each midpoint OpenSTA and ngspice use the
same pi load and measure delay at the driver. A 200 Ω resistor separates
the near and far capacitors. The far end gets 25% of the total load,
capped at 90% of the difference between the total and the smallest grid
load to keep the near capacitance in range for OpenSTA. Each `pi` probe
reports `r_ohm`, `near_ff`, `far_ff` and the ngspice delay in `spice_ps`.

The probe compresses the output current times about the reference by 10% and
rescales current to conserve charge. `CONSUMED` requires a delay drop
of 5–15%, agreement with ngspice within 1%, and an unchanged NLDM control
that responds to a separate table edit. A lumped load provides the
`FALLBACK_NLDM` control. If OpenSTA falls back on the pi load, the report
identifies this and the three-view gate still requires the NLDM checks.
Read `ccs_receiver.status` separately. On a two-stage inverter path, the
OpenSTA 3.1.0 check increases each of four receiver capacitance tables by
20% in turn and compares delay and slew with an unchanged control. A
`NOT_CONSUMED` verdict means the edit produced no change at the report
resolution. A passing view check alone does not establish receiver use.

Missing tools, warnings from OpenSTA, incomplete measurements and
mismatches give nonzero exits and preserve the previous report. Use
`--json` for the status envelope on stdout. The report file is
independent of the worker count. From the repository root, run
`./scripts/check_char.sh target/release/zams --verify-views` for a complete
inverter example and one-worker versus eight-worker comparison.

## Limits

The [characterization examples](../../../docs/analyses.md#cell-characterization) use
educational MOS1 circuits. Qualify an actual cell with its model deck,
process and temperature. The built-in pad uses lumped gate storage and
separate protection diodes. A custom pad must expose a genuine enable pin.
Account for any existing die capacitance before adding `c_comp_pf`.
IBIS filenames must be lowercase ASCII and end in `.ibs`.

Each sweep point starts from independent DC initialization. Liberty
characterization rejects `.ic` cards in the cell or macro netlist because
forcing a node can add startup energy to the measured transition. A
`.nodeset` can still supply an initial guess for the DC solve. A zero load or
an incompatible layout forces a fresh build. An unresolved crossing,
incomplete swing, failed solve, missing pushout bracket or CCS charge error
over 1% prevents publication. Inspect a longer `settle_ps` or a smaller
`max_step_ps` on the offending point. Negative delay and internal energy
are retained. Setup and hold use the first failure observed by the coarse
scan. A failure narrower than the scan spacing can escape detection.

The IBIS voltage grid has at most 100 rows and each waveform has 1000
samples. Voltage samples use microvolt resolution. Negative differential
resistance in the measured Hi-Z or total enabled pad current fails
characterization. Reversals confined to the clamp-subtracted drive tables
or to the transient waveforms (such as Miller kicks) produce diagnostics
on stderr and in the `summary.warnings` array. The exporter applies no smoothing.
A waveform endpoint must agree with the rounded load line within 2% of
the measured swing. Use external validation for signoff.

## Reproduce the checks

From the repository root, run `./scripts/check_char.sh target/release/zams`.
It requires both validators and compares cold single-worker output with
eight-worker output byte for byte. Supply a directory containing your own
`cell.toml` and `pad.toml` as the second argument to check deck-backed cells.
With the [SKY130 bundle](../../../docs/pdk.md) installed, pass `--sky130`
instead to check a nominal 1.8 V inverter with OpenSTA.
For a 1.2 V SG13G2 inverter, pass `--sg13g2 MODELS_DIR PSP103_OSDI`
where the directory contains `cornerMOSlv.lib` and the last argument
names a trusted PSP103 native library.
