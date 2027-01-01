# Sensitivity

`sens` reads `.sens V(out)` or `.sens I(branch)`. Append `AC DEC 10 1 1meg` for phasors. `--probe` overrides the objective. DC/AC axes include passive values, controlled gains, diode Is/Vt, source parameters and OSDI instance W/L in metres. `--top-k K` orders by absolute derivative and preserves signs.

For Spectre decks, `sens --probe 'v(out)' --start 1k` follows sweeps and
`alter` cases scheduled for AC. A DC probe follows the DC schedule.
Explicit `.sens` cards select their own `alter` cases.

Spectre relays expose `rclosed` and finite `ropen` in ohms. Both contacts
contribute in the cubic transition between `vt1` and `vt2`. RF ports expose
`dc` in volts and `z0` in ohms (`r` on a Spectre port). The reference
impedance loads the circuit without contributing thermal noise.

For a voltage-dependent resistor with zero DC drop, AC sensitivity
uses the product rule for `I = V/R`. A continuous kink such as
`abs(v(out,z))` at zero contributes the mean of its one-sided slopes.
This also applies to `mismatch ac`.

AC and transient tables retain scalar capacitors with a nominal value of
0 F. A zero-farad capacitor in parallel with another capacitor has the
same derivative. Connecting both pins to the same node gives a zero
derivative. Transient tables include the gains of Spectre `vccs`, `vcvs`,
`cccs` and `ccvs` sources and their SPICE equivalents.

Transient tables also include diode `rs` when a series branch exists,
JFET `vto`, `beta`, `lambda` and `is`, and BJT `is`, `bf`, `br` and active
Early voltage and series resistances. Voltage- and current-controlled
switches expose `ron` and finite `roff`. A discrete switch must stay in the
same state throughout the recorded transient. Omit `--checkpoints` for
both fixed-state and smooth switches. They require the full tape.

For a resistor, `.control` reads `@r1[r]` and `@r1[g]` in card units so
an `alter` can reuse the value. Waveform saves report the effective resistance
and conductance at the operating temperature across all parallel copies.
For example, at nominal temperature `R1 out 0 1k m=2` gives 1 kΩ in a
control expression and 500 Ω in a saved `@r1[r]` waveform.

For SPICE R, C, L, F and G cards, the value and derivative refer to the nominal card value before parallel copies are merged. For example, `C1 out 0 1n m=3` reports a value of 1 nF. Changing that card by 1 pF changes the total capacitance by 3 pF. The derivative includes this factor and any scaling from enclosing subcircuit calls.

For scalar R, C and L cards in Spectre and embedded SPICE, `sens` and
`stb --sens` report the value of one copy at its nominal temperature.
The derivative includes the temperature factor
`1 + tc1 * dT + tc2 * dT²`, where `dT` is the device temperature minus
`tnom` in degrees Celsius. Parallel copies multiply this factor by `m`
for C and divide it by `m` for R and L.

For SPICE and Spectre decks, DC sensitivities report the resistor value and MOS1 `kp` per copy. The derivative includes the effect of all parallel copies specified by `m=`.

With `--parasitics`, `sens`, `noise --sens` and driven `hb --sens` include the extracted resistors and capacitors. DSPF rows use the device names. SPEF rows use the one-based `*D_NET` order and the local segment number. For example, `r_spef_2_7` is resistor 7 in the second net. Mirrored coupling records contribute one row, and ideal shorts have no parameter row.

## Compact device sensitivities

For a DC amplifier or bandgap reference, run
`zams sens amp.sp --compact bjt --probe 'v(out)' --param np.is,np.bf,q1.area --json`.
The adjoint differentiates the operating point of level-one NPN and PNP
devices with linear R/C/L elements and independent DC sources. Changing
`np.bf` affects every transistor using model `np`. Changing `q1.area` affects
only Q1. Omit `--param` for all supported axes, including source biases.
The DC adjoint accepts `kf`, `af` and `ptf` on model cards. They affect
noise or AC phase and have no DC sensitivity axis. Resistance laws using
`rbm`, `irb` or `tre1` remain unsupported.

For a smooth transient with a trusted native library, run
`zams sens stage.sp --compact osdi --osdi bsim4_ecl.osdi --probe 'v(out)' --param m1.w,m1.l,nch.vth0 --checkpoints 4 --json`.
The objective is the final voltage at the stop time on the `.tran` card.
The reverse sweep includes DC initialization and holds accepted times fixed.
The solver estimates local device partials at two step sizes and contracts
them with the circuit adjoint. It rejects unresolved partials and unsupported
device history. Omit `--checkpoints` to retain every stage. The default axes
are instance W and L. Use `--param` to select other continuous geometry,
multipliers or explicit real model fields. Each model derivative includes
all instances using that card.

Both modes accept `.sens V(out[,ref])` or a voltage probe override and require
an unclamped DC start. Each row gives the flattened parameter name, its
nominal value, the signed voltage derivative per parameter unit and the
nominal `output_v`. For example, a width derivative is in V/m. Use
`--json` for a table that is byte-identical across worker counts.
The `--json` result envelope also records the requested thread count.

## Design sensitivities

For a single SPICE point with top-level parameters, use
`zams sens amp.sp --design width,length,ibias --probe 'v(out);i(vdd)'`.
Each column in the JSON envelope gives absolute derivatives in probe order.
The envelope status is UNKNOWN because the derivatives have no pass/fail criteria.
The requested design point must still satisfy any `.assert` or `.biaschk`
cards, which require a `.tran` analysis.
Use `--values` for the same metrics without differentiation. Supply operating
conditions with repeated `--set NAME=VALUE` and `--temp C`.
Spaces around names are ignored, as in `--design 'll, w1'`. A bare
`--design` before another flag selects top-level parameters except
`nf`, `m`, `nfin` and the implicit temperature names `temp` and `temper`.

With `--parasitics`, any `--set` override or use of `--diffusion-depth`
prints `pre-layout: parasitics extracted from old geometry` on stderr.
This includes overrides outside the `--design` list. The extracted RC
network stays fixed as parameters change.

* DC is the default. For AC magnitude at 1 MHz, use
  `zams sens amp.sp --design width --analysis ac --source Vin --start 1meg --probe 'v(out)'`.
  AC design sensitivity accepts `--source` but uses all the deck's AC phasors.
  To isolate `Vin`, set `AC 1` on that source and omit AC drive on the others.
* Use `--analysis stb --probe 'ugbw;pm'` with a .stb sweep. Zams selects the
  lowest phase margin in degrees (`pm`) and its unity gain frequency in Hz
  (`ugbw`). Derivatives include the movement of that crossing. Use `gm` for
  the lowest gain margin in dB.
* Use `--analysis noise --start 1meg --source Vin` for one output PSD. Set `--probe 'v(out)'` or use the output from the deck’s `.noise` card.
* Use `--analysis tran --probe 'v(out);rise(out,0.5)'` with .tran for a
  terminal value and first rising crossing in seconds. Use `fall` for a
  falling crossing. Both names are case-insensitive. The reverse sweeps
  share one tape and hold the accepted adaptive grid fixed. Memory scales
  with the number of stages.

The card map includes all devices sharing a parameter. Optional
`--diffusion-depth 100n` replaces MOS diffusion areas and perimeters using
rectangular stripes starting at source, total W and integral nf. Omit it
to use the original card expressions. The report lists each selected model
cell in lookup order with bounds Lmin, Lmax, Wmin, Wmax. At a shared edge,
the derivative describes the selected model only. Avoid interpreting a
central difference across a model change as a local slope.

For a parameter whose nominal value is zero, Zams probes the elaborated
device and model values to choose a difference step. The card map and
any full simulation differences use the same step. A one-row `.data`
table supplies the nominal values for its columns.

If any use of a parameter lacks an adjoint derivative, the whole column
uses central differences of the full simulation (`central_fd`). For example,
a parameter shared by a resistor and a coupling coefficient or a transient
stop time normally requires two additional forward solves. At a bin boundary,
Zams uses a second-order one-sided difference within the selected cell
(`interior_fd`).

Independent adaptive time grids can amplify integration error in either
transient difference. If step counts differ, steps are repeatedly rejected
or adjacent slopes disagree beyond the numerical tolerance, Zams compares
two spacings at tighter relative tolerances. It reduces the spacing if a
wider step leaves the model bin or parameter domain. One-sided differences
include a new nominal solve at each tolerance. The `fallback` field records
this refinement.

Zams reports exit 5 (`INCONCLUSIVE`) if the refined slopes differ by more
than 5% and their difference over the wider span exceeds four times
`rtol * abs(nominal) + atol`. Here `rtol` is the tighter of the deck setting
and 1e-7. The absolute tolerance is `vntol` for voltages and `abstol` for
currents. For crossings, Zams converts `vntol` to seconds using the local
slew rate, `vntol / |dv/dt|`. It uses the smaller estimate from the two
initial stencil points, with the minimum time step as a lower bound.
Instantaneous jumps use the minimum time step.

A missing threshold crossing or loop metric stops
`sens --design` with exit 5 (`INCONCLUSIVE`). The same status applies
when `mismatch tran` cannot find a requested trigger or target crossing.

For `mismatch tran`, a turning point within the absolute voltage tolerance
of the threshold can add or remove a pair of edges. Zams reports that
contact as inconclusive. At an inductive voltage jump, either limit within
the tolerance also makes the crossing inconclusive. A strict jump crossing
has zero first-order timing sensitivity because the source corner is fixed.
The mismatch projection checks each limit separately and returns exit 5
if one standard deviation of its voltage reaches the threshold. This check
applies to both ends of a delay, even if their timing shifts cancel.

The work record counts actual forward calls, reverse requests and card
elaborations. FD is a subset of plain calls. Optional `--profile` adds
elapsed nanoseconds for
ordinary work, taped solves, transient reverse sweeps, card stencils and the DC, AC or noise
solver portion of ordinary work.
Timing fields vary between runs.

## Rank extracted wires

Run `zams sens route.sp --spef --probe 'i(vsrc)' --top 10 --json` in the example directory. Both `sens` and `why` use one deck point and either `--parasitics FILE` or a single matching `.spef` or `.dspf` beside the deck.

When a source specifies both a DC value and a waveform, wire rankings and DC or AC measurements in `why pex` use the DC value for bias. A transient measurement in `why pex` uses the waveform.

Select the output with `.sens` or `--probe`. For AC use `--start 1meg` or the deck's sensitivity sweep. A `DEC N` sweep multiplies the start frequency by `10^(k/N)` for successive integers k from zero and stops before exceeding the final frequency. A bare voltage gives magnitude (gain for unit AC input). Use `vr(out)`, `vi(out)`, `vp(out)` or `vdb(out)` for real part, imaginary part, degrees or dB.

`zams why filter.sp --spec 'vm(out) >= 0.9' --start 1meg --json` checks the limit and ranks contributors. CSV adds a `verdict` column (`PASS` or `FAIL`) for limits. Named `.meas ac ... FIND ... AT=...` uses its own frequency. Phase measurements, limits and sensitivities use degrees unless `.control` sets `set units=radians`. Unsupported measures and undefined derivatives (such as magnitude at zero) stop the report.

JSON `culprits` give the extraction file, line, net, segment, layer and coupling partner. Same-net capacitors have null `aggressor_net`. SPEF names retain escaped dividers so a literal slash in `xw\/out` stays distinct from the hierarchy in `xw/out`. Layers come from annotations, comments like `// layer=M4` or segment IDs like `R_M4_12`. Otherwise the layer is `unknown`, even for metal names on nodes or nets.

Signed `fractional_impact` equals `sensitivity` times nominal ohms or farads. A 1% increase predicts 0.01 times that impact. Rank by absolute impact, breaking ties in file order. Sweeps give one ranking per frequency in `points`.

`--reduction schur` eliminates passive nodes exactly and recovers internal solutions and adjoints. `--rc-fmax 1meg` selects TICER at a 1 MHz band edge. Its derivative holds pivots and clamps fixed, so perturbations that change topology can give different results.

Keep the `*%wire` comments in reduced DSPF from `zams pdk rc --reduce`. They add size but preserve original identities, values and reduction settings for ranking without the extraction. The report names the export source. For an unchanged subcircuit with a named return and every node exposed as a formal, the report cites the matching card in the portable DSPF. Moving the ground declaration or renaming the input leaves this export unchanged.

## Checkpointed transient sensitivity

Save as `ladder.sp` and run either command below.

```spice
RC ladder with ramp current
Vbias in 0 0.75
Iin 0 mid PWL(0 0 2n 0.6m)
R1 in mid 700
C1 mid 0 0.4p
R2 mid out 1200
C2 out 0 0.6p
.tran 62.5p 2n
.options method=trbdf2 reltol=1e-10 vntol=1e-13
.sens V(out)
.end
```

```sh
zams sens --netlist ladder.sp --checkpoints 4 --json
zams sens --netlist ladder.sp --probe 'tran(v(out),checkpoints=4)'
```

Use `--probe 'tran()'` to take the output from the `.sens` card. For replayable circuits, Zams bounds checkpoint storage by default. To choose a budget, specify a positive count once. It includes the initial state. Smaller budgets increase replay. JSON reports the peak snapshot count in `checkpoints_used` for an explicit budget and zero when you omit it.

The objective is a final voltage relative to ground or a branch current such as `i(b1)`, including the effect of DC initialization. Measure the current away from a voltage step. For a parameterized step time, use `sens --design td --analysis tran` to include edge motion. Trap, Gear and backward Euler use the forward simulation’s adaptive steps, including refinement at waveform corners. The adjoint holds the accepted times fixed. Read `parameter`, `value` and signed `derivative`. Expect about −58 µV/Ω for R2.

The SPICE level 1 MOS transient `.m` derivative includes channel current, gate and junction charge, and drain and source series resistance.

For SPICE level 1 MOS devices with `tox`, the CLI includes Meyer gate
storage in the `.w`, `.l` and `.tox` derivatives for transient and AC
analysis. Driven `hb --sens` includes the Meyer charge in both geometry
derivatives, `.w` and `.l`, at each requested harmonic.
Each row applies to one instance. The `.tox` derivative includes
changes in process-derived channel parameters. To check a transient
derivative by finite differences, keep the time grid fixed and refine
the step near transitions between operating regions.

For BSIM4 and PSP103 the [transient parameter selector](../crates/zams-solve/src/checkpoint_sens.rs) uses positive finite real instance coordinates supported by the descriptor. Candidates are `w`, `l`, `m`, `$mfactor`, `mult` and explicitly set `nf`, `ad`, `as`, `pd`, `ps`, `nrd`, `nrs`, `sa`, `sb`, `sd`. Aliases share a column. Integer-only BSIM4 `nf` is excluded. This covers continuous geometry and multipliers on replayable devices. Check the reported rows before assuming an axis exists. Use cx/ax without UIC or startup clamps. See [checkpoint limits](limits.md#incremental-simulation-and-checkpoint-limits).

Transient CLI adjoints reject transmission lines (`TLINE_UNSUPPORTED`)
and controlled sources with positive transport delay (`TD_UNSUPPORTED`).
The diagnostic identifies the element and its card. The same restriction
applies to transient mismatch when it uses an adjoint.

## Rust solver adjoints

For a lossless transmission line, `Circuit::dc_sensitivity` and
`Circuit::ac_sensitivity` report `t1.z0` in ohms and `t1.td` in seconds.
Both derivatives are zero at DC, where the line is an ideal connection.
With `T1 near 0 out 0 Z0=50 TD=1n m=2`, the solver uses 25 Ω and reports
the derivative per ohm of the 50 Ω card value, holding `m` fixed.

For a smooth transient starting at DC, call
`Simulator::tline_transient_sensitivity(stop, "t1.z0")` to differentiate
the final voltages and branch currents on the accepted time grid.
This method rejects `TRAL=on` and `--preset mx`. Line delay sensitivity
(`t1.td`) is DC/AC-only. Changing the delay moves arrival breakpoints
across interpolation knots, so the transient method rejects `t1.td`
before advancing time.

Call `checkpoint_sens::checkpointed_objective_sensitivity` with
`CheckpointSchedule::single_sweep(budget)` for fixed or adaptive runs.
`TransientObjective` supports terminal and differential voltages, samples,
window integrals and averages, and the first simple threshold crossing.
Samples and windows interpolate accepted endpoints linearly. Crossings
use dense output for time and slope. On short steps, the same monotone
edge can establish more than eight absolute tolerances of swing on
each side of the threshold. Missing, grazing or ambiguous crossings
fail. Refine the step if either endpoint slope differs from
the secant by at least 50%. Linear dense output checks adjacent steps
for turns. Full tape and checkpoints reject UIC at time zero because
parameters can affect initial charge projection.

Gradients freeze the accepted grid and events. Metadata grows with steps
and events, recording times, step lengths, methods, orders, breakpoints
and guard events. The budget caps snapshots and buffered steps separately.
For one sweep use at least `ceil(sqrt(N))` for N accepted steps (100 for
10,000). Smaller budgets can repeat replay. Check central differences
with `replay_objective` on rebuilt simulators matching topology, method,
adaptive setting and source corners. It reuses recorded stencils without
rerunning the controller or guards. Taping disables native bypass and
Newton chord reuse on that simulator. Switches, hidden state, projected
jumps, TRAL and stochastic transient noise are unsupported.

`Circuit::dc_sensitivity`, `ac_sensitivity` and `noise_sensitivity` return
signed derivatives in flattened parameter order. MOS1 `.w` and `.l` use
meters and `.vth0` is signed. AC and noise reject threshold, the linear
to saturation boundary and discontinuous body-effect or gate-charge
derivatives. At zero drain bias, tie drain and source (MOS capacitor)
or keep both in cutoff outside gate-charge kinks. For separate nodes
source overdrive must satisfy `u <= -phi - margin` (Meyer) or
`u < -6.25 mV - margin` (Ward–Dutton), including rounding margin.
Model parameters apply per temperature-adjusted stamp. Combine local
derivatives for shared process draws with DC and AC mismatch projections.
Scoped OSDI parameters use local descriptor stencils. Noise supports
independent built-in resistor, diode and MOS1 spectra. Pass `None` for
output PSD or a source name for input referral. Both include DC bias shift.
