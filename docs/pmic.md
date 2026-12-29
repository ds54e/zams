# Switching converters and PMIC checks

The example in `scripts/pmic/feedback.sp` is a 1 MHz synchronous buck.
Run these commands from the repository root.

```sh
zams pss --poincare --netlist scripts/pmic/feedback.sp --period 1u --power-breakdown --json
zams pss --pac --netlist scripts/pmic/buck.sp --period 1u --source Vctrl --probe 'v(out)' --frequency 100k
zams stb --periodic --period 1u --netlist scripts/pmic/feedback.sp --probe Vprobe --start 100k
zams stb --fra --period 1u --netlist scripts/pmic/feedback.sp --probe Vprobe --start 100k --fra-volts 20m
zams study pmic scripts/pmic/study.json --threads 4 --json
```

For `sim --fixed-clock` and `pss --poincare`, the default TR-BDF2 method
subdivides a step when the estimated charge error at a discrete switch
terminal exceeds tolerance. This can happen when a diode clamps a charged
node faster than the gate drive changes. The clock period stays fixed.
The `scaled_lte` column measures the error estimate for skipping cycles.
It is zero on a single explicitly integrated cycle, even when the solver
had to shorten steps within that cycle.

## Converter sensitivities

Measure four cycles of the [smooth synchronous buck](../crates/zams-cli/examples/pmic_buck.sp) after startup.

```sh
zams pmic --sens --netlist crates/zams-cli/examples/pmic_buck.sp --source Vin --load Rload \
  --start 16.127u --stop 20.127u --param L1,Cout,Resr,Shi.ron,Rload --threads 4 --json
```

The [boost converter](../crates/zams-cli/examples/pmic_boost.sp) uses the same
window and parameter names. For the [LDO](../crates/zams-cli/examples/pmic_ldo.sp),
rank the PMOS pass device and output network by mean output voltage.

```sh
zams pmic --sens --netlist crates/zams-cli/examples/pmic_ldo.sp --metric v_out \
  --param Mpass.w,Mpass.kp,Resr,Cout,Rload
```

The solver starts at DC and uses fixed TR-BDF2 steps by default. An explicit
integration method and maximum step in the deck take precedence. Choose a step
that resolves each switching edge. Halve it to check convergence of input power
and ripple. Both switching examples use 2 ns. Use positive passives, negative
`VH` for SPICE `S` switches and continuous drive waveforms. The adjoint holds
the accepted mesh fixed. Run decks with mandatory `.assert` checks through
`zams sim --soa` separately. Both sensitivity commands reject these checks and
startup overrides.

The default ranking includes R, L, C and the on-resistance of each switch
(`ron` for SPICE `S`, `rclosed` for Spectre `relay`). Use `--param Slo.rclosed`
to select a single relay contact. A finite `ropen` can also be selected.

`summary.efficiency` is mean load power divided by mean power delivered by
the selected voltage source. `v_out` is the mean voltage in load pin order.
Power and voltage averages include partial steps at the window boundaries.
`v_ripple_pp` uses only accepted endpoints inside the window.
If extrema tie, `ripple_tied` is true and the derivative
averages the gradients of the tied maxima and minima separately.

Use `--metric v_out` or `--metric v_ripple_pp` to change the ranking from
efficiency. Each row of `summary.sensitivities` gives the nominal parameter
`p`, its derivative `sensitivity = dy/dp` for the chosen metric `y`, and
`normalized = p (dy/dp) / y` (null at zero). Rows descend by absolute
`p (dy/dp)`. The `d_*` columns give derivatives of all three metrics.
Each switch axis applies to one flattened instance, even for a shared model.
Both sensitivity commands use `--threads` to partition independent derivative
calculations. JSON records `provenance.threads = 1` for the single trajectory
at each operating point, so the complete report is identical across budgets.

## Selecting a measurement

Use a zero-volt series probe with its positive pin on the return side and
negative pin on the drive side. Keep the loop closed. For FRA, use
`--ret-ref NODE` and `--drv-ref NODE` to sense each voltage relative to its
local Kelvin reference. Both default to ground.

* `tv_real,tv_imag` give the negative ratio of the two differential voltages
  during series voltage injection. Compare this with the ratio of two XF
  readouts from the same probe.
* `tian_real,tian_imag` give bidirectional Tian gain using the series voltage
  and shunt current experiments at the probe. Compare with the sideband-zero
  gain of periodic STB.
* `directed_real,directed_imag` use the directed STB convention. Reverse
  transmission and loading can make all three gains different.

For DC-biased circuits the ordinary STB grid works without a transient card.
For converters, specify the period and a TR-BDF2 transient grid. Choose
frequencies that complete whole cycles in at most 10,000 switching periods,
up to 0.45 times the switching frequency. Each tone starts from the same
settled strobe. The leading multiplier sets the time for transients to decay
by a factor of one million. The run is inconclusive if settling and readout
would take more than ten million nominal steps per tone.

Peak injections default to 1 mV and 1 µA. Use `--fra-volts` and `--fra-amps`
to change them. The reported gains use half the requested drive.
`linearity_error` is the largest relative complex change between the two
amplitudes, using a gain floor of 1e-8. Above `--linearity-tol` (default
0.01) the result is INCONCLUSIVE. Reduce the amplitude for clipping, or
increase it if numerical noise dominates.

## Event shooting

If a converter changes conduction mode during startup, use `--startup 100u`
with `stb --periodic` or `stb --fra --period T` to simulate the first 100 µs
before shooting. The default is zero seconds. The first sweep frequency
still comes from `--start` in Hz.

Keep discontinuities away from the strobe. Resolve every dead-time gap and
provide a freewheel path. Event shooting accepts simultaneous ideal clock
edges. For two distinct state-dependent switch guards it checks the two
intermediate charge projections, guard rates and additivity of flow and
output changes. An ambiguous order produces INCONCLUSIVE with a dead-time
hint. A PAC drive that separates otherwise simultaneous clock edges can
also require dead time.

For circuits with linear charge storage, a capacitor can connect directly
to an ideal supply or to either side of a zero-volt probe. At a switch event
the solver uses the outgoing voltage slopes to recover the source currents.
With nonlinear charge storage, a source constraint can still produce
`singular jump projection`.

The JSON Floquet check gives the modulus of the leading multiplier and
records the signed complex value in `reason`. Growth beyond the mesh
uncertainty fails with exit 1. Marginal or unresolved modes give exit 5.
Through 256 unknowns the event analysis computes a full spectrum. Above
that it checks critical Ritz values (modulus at least 0.95) in both
directions. The deflated power norm for the remaining modes is an
estimate. Individual well-damped Ritz values can be approximate.

PAC and periodic STB select event shooting automatically for discrete
switches. PAC reports the refined sideband and the absolute complex
difference from the coarser mesh in `error_estimate`. Reduce the transient
step to check convergence, especially on switching nodes. These analyses
require a forced orbit. Interpret periodic STB as a scalar sideband-zero
measurement. Use the complete closed-loop stability check to assess
subharmonic oscillation.

## PMIC manifests

The sample manifest in `scripts/pmic/study.json` uses schema `zams.pmic/1`.
Each object in `tests` has a unique `name`, a `kind` and a `netlist` path
relative to the manifest. Each test uses one nominal deck. Supply the
stimulus, including any fault switch, in that deck. Values may be JSON
numbers in SI units or strings with SPICE suffixes. Optional `limits`
bind the following metrics. Without a limit the measurement is reported.

| Kind | Inputs | Limit keys |
| --- | --- | --- |
| `psrr` | `source` supply name, output `probe`, `frequencies` array, `period` for switched PAC | `min_db` at each frequency |
| `load_step`, `line_step` | Output `probe`, `target`, absolute `band`, optional `start` in seconds | `max_undershoot_v`, `max_overshoot_v`, `max_settling_s` |
| `soft_start` | Same inputs plus `current` probe. Forces UIC | `max_drop_v`, `max_inrush_a`, `max_regulation_s` |
| `short_circuit` | Same inputs plus `current`, fault `start` and `release` times | `max_peak_a`, `max_foldback_a`, `max_recovery_s` |
| `soa` | `devices` array with `name`, `voltage` and/or `current` | Per-device `max_v`, `max_i`, `max_w` |

PSRR is −20 log10 of the output magnitude for a unit supply perturbation.
Exactly zero gain gives infinite PSRR and passes any finite `min_db`.
JSON reports null for the value and margin and explains the zero gain in `reason`.
Settling uses the last band entry and requires the final 10% of the
observation window to be in regulation. Startup drop measures the largest
decline from any earlier high. Foldback uses absolute current immediately
before release. Recovery time starts at release.

Startup and step tests grade circuit solutions at step boundaries and
inside each step. The solver checks sinusoidal source extrema and uses
interpolation to locate possible turning points, then solves for the
values there. Reduce the maximum step to check convergence for narrow peaks.

Use `v(p,n)*i(branch)` for product stress with `sim --soa`, `.soa` or
`.assert`. Use a branch with the intended current orientation. The SOA
solver checks both jump limits and verifies candidate interior extrema
by replay. Each JSON check includes the signed peak, its `t_s` and
`dwell_s`, the total time beyond the limit estimated from dense output.
Dwell excludes private replays. A limit on absolute power includes both
absorbed and delivered power.

## Reproducing the numerical comparison

Run `python3 scripts/pmic/oracle.py /path/to/zams /path/to/ngspice` with
ngspice-47. The script locates every PWM crossing and integrates the
piecewise-constant Thevenin drive over a coherent window. Both switch words
have identical series resistance, so the exact LC frequency response
converts this integral to output and switch-node phasors. The ngspice
runs use 20 mV peak injection, T/2000 and T/4000 maximum steps, and must
agree within 0.15 dB and 1°. The acceptance limits are 0.05 dB and 0.3°
against the event calculation and 0.5 dB and 3° against ngspice.
