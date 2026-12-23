# Cell characterization

From the example directory, run the [eleven-cell library](cell.toml)
or the [three-state pad](pad.toml).

```sh
zams char --liberty cell.toml --out cell.lib --threads 8
zams char --ibis pad.toml --out pad.ibs --format json
```

Use a flat TOML file with one assignment per line, double-quoted names and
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
| `netlist` | Optional single-cell SPICE deck path relative to the spec. The default uses built-in MOS1 cells. |

To use a PDK, prepare a [trusted deck](../../../docs/pdk.md) with one top-level cell
instance, power terminal `vdd`, ground `0` and the pins below. Leave supply,
input stimuli, ammeter, fixture and external loads to the command. Use the
cell name to select the function and pin contract. For example, an inverter
wrapper can instantiate `X1 a y vdd 0 my_inv`. Set `cell = "INV"` and
`netlist = "wrapper.sp"` in the same spec. Include model cards and a
single process and temperature point in the wrapper.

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
stored bit before the final DC solve. Setup and hold use the largest load
and a data-slew by clock-slew grid. DFF and PAD transients use Gear2 for
both built-in cells and supplied netlists. DFF setup and hold runs limit
the step to 1/40 of the shorter physical ramp. LATCH includes clock-to-Q
timing and a positive-unate data-to-Q arc measured with the clock high.

Each input capacitance is the mean leakage-corrected charge in the
direction of the input transition divided by VDD. Timing arcs contribute
both half-swings across all grid points and conditions. Each half-swing
subtracts the integral of the linear interpolation between the two static
input currents during the ramp. For DFF data and PAD enable, a separate
rising edge uses the smallest slew and load.

IBIS uses a common time origin for rising and falling edges into 50 ohms
to each rail. At each supply corner, the disabled pad current magnitude
must be at most 1% of the corresponding enabled drive for both data states
at 25%, 50% and 75% of VDD.
The validator runs before publication when available. Add
`--strict-external-check` to require OpenSTA (`sta` or `opensta`) or
`ibischk5` on PATH. A validator error or warning leaves the previous file intact.

Use `--cold` to rebuild every point. The `--format json` report uses
`zams.envelope/1` with schema `zams.char/1`, the spec digest, fallback build
count and external check status. Add `--audit` for full precision measurements
in SI units. Liberty `raw` columns are slew, load, reference time, delay,
transition, internal energy, rail energy, leakage energy, output voltage
change, C1, C2 and input charge. The `pin_charges` array reports the mean
charge used for each scalar input capacitance in coulombs. Output and meter
arrays alternate time and sample. IBIS bias rows contain the pulldown, pullup, ground clamp and
power clamp currents per corner. Waveform arrays alternate time and voltage.

## Limits

The [characterization examples](../../../docs/analyses.md#cell-characterization) use
educational MOS1 circuits. Qualify an actual cell with its model deck,
process and temperature. The built-in pad uses lumped gate storage and
separate protection diodes. A custom pad must expose a genuine enable pin.
Account for any existing die capacitance before adding `c_comp_pf`.
IBIS filenames must be lowercase ASCII and end in `.ibs`.

Each sweep point starts from independent DC initialization. A zero load or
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
on stderr and in the JSON `warnings` array. The exporter applies no smoothing.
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
