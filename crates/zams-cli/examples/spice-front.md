# SPICE models, parasitics and waveform output

`sim`, `dc`, `ac` and `mc` accept a library section in the input deck. Paths inside the section resolve relative to the containing file. For example, an IHP inverter can use the PDK directly.

```spice
IHP inverter
.lib "models/cornerMOSlv.lib" mos_tt
Vdd vdd 0 1.2
Vin in 0 PULSE(0 1.2 100p 50p 50p 450p 1n)
Xp out in vdd vdd sg13_lv_pmos w=1u l=0.13u
Xn out in 0 0 sg13_lv_nmos w=0.5u l=0.13u
Cload out 0 10f
.tran 10p 1.2n 0 0.5p
.meas tran low find v(out) at=400p
.end
```

```sh
zams sim --netlist inverter.sp --osdi osdi/psp103.osdi \
  --probe 'v(in),v(out),i(vdd)' --wave-out inverter.xwf --json-out stats.json
```

In SPICE mode the case-insensitive suffix `mil` means one thousandth of an inch.
For example, `1mil` and `25.4u` both give `25.4e-6`, while `1m` gives `1e-3`.
Spectre uses its own case-sensitive scale factors. Write `25.4um` in Spectre.

Outside measurements, SPICE rejects the [ambiguous suffix `a` or `A`](../../../docs/spice-front.md).
Write `1e-18` for atto or `1amp` for one ampere. Scaled currents such as
`1mA` still mean `0.001` ampere. In Spectre, `1000a` means `1e-15`.

In xschem netlists, `tran` inside `.control` and `.endc` supplies the same analysis as a `.tran` card. If the deck already has an analysis card, `run` uses it without adding another analysis. Put `meas tran` or `measure tran` after the `tran` it measures. Each run has its own measurement names.

Put solver settings such as `option reltol=1e-5` or `options method=gear` before the first `run` or analysis command. They apply to the whole deck. Zams accepts output settings such as `set filetype=ascii`, `set numdgt=17` and `set wr_singlescale wr_vecnames`. Use CLI probes and output flags to select the results. Zams skips `save`, `write`, `wrdata`, `plot`, `print` and `quit` without executing them.

Inside the block, comments may contain commands or delimiters. Zams skips lines starting with `*`, strips comments beginning with `;`, `//` or a whitespace-separated `$`, and supports nested `/* ... */` comments. Unsupported commands such as `alterparam`, `alter`, `let`, `reset`, `set temp`, loops and conditionals stop the run with the file and line number.

Use `--probe` to select output columns. Zams checks the syntax of `.probe` and top-level `.save` and `.print` cards, including continuation lines, without looking up names or adding output columns. For example, `.print tran v(x1.x2.out,0) i(x1.x2.vsense)` names a differential voltage and a branch current.

Analysis keywords and signal names ignore case. Repeated signals on a card count once. Zams accepts `.save all` and reports malformed or unknown signal expressions on `.save` and `.print` at the card's starting line. The `.probe` directive also accepts simulator-specific outputs.

With `.option savecurrents` or `.options savecurrents`, `sim`, `op` and `dc` default to the named branch currents in alphabetical order. For example, `L1` and `Vin` produce `i(l1)` and `i(vin)`, positive into the first terminal. This includes devices with a current variable such as switches using `switch=branch`. Resistors and independent current sources have no named branch variable. The flag accepts `true`/`false`, `on`/`off`, `yes`/`no` and `1`/`0`, ignoring case.

On `sim` and `dc`, an explicit `--probe` selects only the requested columns. On `op` and `dc`, `--instance NAME` requests the selected device's operating-point table even with `.option savecurrents`. For `dc`, use only one of these flags at a time.

By default, transient analysis starts from a DC operating point. Use `.ic V(out)=1` to hold a node at 1 V during initialization or `.nodeset V(out)=1` to give Newton a starting guess.

Both directives accept parameter expressions and ignore case in `V(node)`. Each target names one node. Separate assignments with whitespace or a comma. A differential target such as `V(out,ref)` is invalid.

```spice
.param supply=1.8
.ic V(out)={supply / 2}, v(ref)=0
.nodeset v ( Bias ) = {min(supply, 1)}
```

Repeated assignments of the same voltage are accepted. Two different values for the same node within `.ic` or within `.nodeset` stop the run, even across separate cards. If `.ic` and `.nodeset` disagree, `.ic` takes precedence. Zams warns once per conflicting node in name order for each elaborated point.

To skip the operating point, append `UIC` to `.tran TSTEP TSTOP [TSTART [TMAX]]` or pass `--uic` to `zams sim`, its alias `zams tran`, or `zams mc --analysis tran`. Spectre `tran ... skipdc=yes` selects the same startup. An explicit `skipdc=no` conflicts with `--uic`.

With UIC, `.ic` supplies the initial node voltages used to compute stored charge. A capacitor's `ic=` sets its own voltage from the first terminal to the second, overriding the difference implied by `.ic` for that capacitor. An inductor's `ic=` sets its initial current in the same direction. Unspecified node voltages and inductor currents default to zero. `.nodeset` supplies no stored charge.

```spice
* Two discharges with a 1 us time constant
C1 a 0 1n ic=2
R1 a 0 1k
L1 b 0 1m ic=2m
R2 b 0 1k
.tran 100n 2u 0 10n UIC
```

Every CLI JSON report includes `"schema_version": 1`. Tables use `--format json` and contain `columns` and `rows`, including `pss`, `pac` and `pnoise`. A transient sweep carries one version for the entire `runs` array. For multiple monitors, `zams soa` keeps the ordered array and versions each monitor object.

With `--phase-counters`, JSON reports from `sim`, `dc`, `mc` and transient benchmark cases include a `phase_counters` object. It keeps all seven flat integer counters and adds its own `schema_version` of 1 and a `solver_phases` breakdown.

| Phase | Fields | Meaning |
| --- | --- | --- |
| `newton` | `iterations` | DC iterations, harmonic balance corrections or transient OSDI Newton iterations |
| `lu` | `calls`, `factorizations`, `refactorizations` | Total cached sparse LU calls and their split by operation |
| `lu` | `structural_nnz`, `factor_nnz`, `fill_in` | Nonzeros at the last accepted transient step and the nonnegative difference between factor and structural counts |
| `lte` | `rejections` | Transient steps rejected for local truncation error |

`sim` reports each sweep point separately. Tables sum the work across runs and keep the nonzero counts from the run with the largest final fill. With CSV output, the `phase_counters=` line on stderr keeps its original seven-key format.

`zams sim --profile` writes a `startup_timings=` JSON line to stderr for each run. With `--json-out FILE` or `--json-out -`, the same object appears as `startup_timings` in the single run report or in each entry of `runs` for a sweep. These wall times are integer nanoseconds and stay separate from `phase_counters` and waveform samples.

| Field | Work measured |
| --- | --- |
| `parse_ns` | Deck elaboration, excluding OSDI loading. The first point also includes reading inputs and building the sweep plan. |
| `osdi_load_ns` | Library verification, PDK lookup and loading during elaboration. Zero when no OSDI libraries are used. |
| `qualify_ns` | Device stamping, including instance setup and model qualification. |
| `build_ns` | Final circuit construction and any DC feedback validation. |
| `solve_ns` | Initialization or restart plus transient advancement, including sample callbacks. |

The `profile solver` line on stderr shows the effective settings for each run.
`sim` and `pvt sim` accept the same transient switches. A switch without a
value means `on`. Repeat the settings when restarting a checkpoint.

| Option | Default | Effect |
| --- | --- | --- |
| `--condense` | off | Reduce eligible passive RC rows. Private OSDI rows also qualify with `--tral off`. |
| `--step-ladder` | off | Round adaptive step proposals to eight levels per octave. |
| `--chord-depth N` | 1 | Allow 1 through 4 Newton chord updates per tangent. |
| `--tral` | on where supported | Reuse eligible device evaluations. Delay history disables reuse. |
| `--tral-certify` | off | Require TRAL and check residuals and charge defects. |

`condensed_rows` counts rows in the latest successful reduction.
`condense_fallbacks` counts retries with the full matrix. `certify_evals` counts
native residual evaluations for latent devices and `defect_wakes` counts
failed checks that woke at least one device.

Transient noise defaults to white noise. A diode with nonzero model `KF` requires `.trannoise flicker=yes` with a noise bandwidth or the corresponding CLI options. With `flicker=no`, such a diode stops the run before simulation.

With `.option switch=branch`, the on-state equation uses a minimum resistance of 1e-12 Ω so the branch current remains determined during capacitor charge jumps.

The `.option` and `.options` directives and option names are case-insensitive. Separate settings with spaces or commas. If a name repeats within a card or across cards, the last active setting wins. For example, `.option trannoise_fmax=1Meg TRANNOISE_FLICKER` enables flicker noise and a later `.OPTIONS trannoise_flicker=off` disables it.

Use `.options maxord=1` to limit transient integration to backward Euler. With `maxord=2` or no order limit, `method=trap` (the default) uses trapezoidal integration and `method=gear` or `method=bdf` uses Gear2. Only integer orders 1 and 2 are supported.

Zams reports each unknown option name once in alphabetical order and stops the run. To model winding resistance, place a resistor in series with each inductor. Zams does not support ngspice’s `rseries` option.

Element names are case-insensitive and must be unique within each selected scope. This includes coupling cards such as `K12`. Separate subcircuit instances can each contain their own `R1`.

Delayed AM and SFFM sources are zero before `TD`. A CSV print sample at `TD` reports the initial carrier value. For affected probes, `--wave-out` records both sides of a jump at the same timestamp on either grid, even when `TD` falls between print times.

Behavioral sources take `Bname p n V=expr` or `I=expr`. Expressions can read time, parameters, node voltages and branch currents.

From highest to lowest precedence, expressions use powers (`^`, `**`), unary signs, multiplication and division, addition and subtraction, comparisons, `&&`, `||`, then the conditional operator (`?:`). Powers associate right to left. All six comparisons (`==`, `!=`, `<`, `<=`, `>`, `>=`) share one level and associate left to right. With `cmd` at 1 V and `sense` at 2 V, `v(cmd)==v(sense)>0.5` evaluates as `(v(cmd)==v(sense))>0.5` and returns 0. Write `v(cmd)==(v(sense)>0.5)` to compare against the threshold result and get 1.

E/G use a pair of control nodes and a gain. F/H use a named controlling branch and a gain.

A K card such as `K1 Lp Ls {gain / 2}` couples two distinct inductors in the same scope. The inductors can appear before or after the K card. The signed coefficient must evaluate to a finite value in `[-1, 1]`. Each pair can appear only once per instance, even if a second card reverses the names.

A Gaussian in a global `.param` supplies one process draw to every instance in a trial. A Gaussian in a subcircuit parameter or device field supplies a mismatch draw keyed by its hierarchical name. The PDK expressions control variation through switches such as `mc_pr_switch`, `mc_mm_switch` and `mm_ok`. Reordering siblings or adding an unrelated draw preserves existing samples.

Use `--param-seed N` to select the realization for a single analysis. For multiple dies, run `zams mc --netlist pair.sp --probe 'v(out)' --runs 100 --seed 7`. Trial zero uses the same deck draws as a single analysis with parameter seed 7. Each later trial gets a new realization, independent of worker count. An explicit `--param-seed` selects the deck seed when sampling a source with a separate `--seed`.

Hierarchical probes use a dot between nonempty path components. The same rule applies to each node in a differential voltage and to branch names. Within a component, spell a literal dot as `%2e` and a percent sign as `%25`. For example, `v(x1.x2.m)` selects node `m` in nested instances `X1` and `X2`. The same node in an instance named `X1.X2` is `v(x1%2ex2.m)`.

E and G sources also accept a `TABLE` of input and output pairs. E outputs volts and G outputs amperes. The default matches ngspice-47's piecewise-linear transfer, including its rounded corners. Use `interp=pchip` for a monotone cubic on each interval. It passes through every knot, has a continuous slope, and clamps to the endpoint values outside the table. AC uses the slope at the DC operating point.

```spice
Eclip out 0 TABLE {v(in,ref)} = (-1,-2) (0,0) (1,2)
Gload p n TABLE {v(ctrl)} = (0,0) (1,2m) (3,3m) interp=pchip
```

E/G `LAPLACE` takes differential control pins followed by numerator and denominator coefficients in ascending powers of s. These cards implement a voltage low-pass and a current high-pass with the same time constant.

```spice
.param tau=1u
Elow low 0 LAPLACE in ref 1 / 1,{tau}
Ghigh out 0 LAPLACE in ref 0,{tau} / 1,{tau}
```

With `--typed-vams`, the equivalent voltage low-pass is `V(low) <+ laplace_nd(V(in,ref), {1}, {1,tau});`. The `laplace_np`, `laplace_zd`, and `laplace_zp` forms also accept roots as real and imaginary pairs. A pole at the origin requires feedback that yields a regular DC operating point in the assembled circuit. Smooth filters support `--save-state` and `--restart` with the same coefficients, tolerance, and solver configuration.

Spectre `svcvs` and `svccs` list the output terminals before the control terminals and specify coefficients in ascending powers of s. For example, `amplifier (low 0 in ref) svcvs numer=[2] denom=[4 4u] gain=3` has DC gain 3. Replacing `gain=3` with `gainfactor=3` multiplies the coefficient ratio directly, giving DC gain 1.5. Specify at most one. The default is `gain=1`. For a numerator with a zero at the origin, Spectre uses `gain` as a multiplier.

The numerator degree can range from zero to the denominator degree, with a maximum denominator degree of eight. The denominator may have one pole at the origin if the numerator has a nonzero constant term. For this case, specify `gainfactor` in Spectre because the filter has no finite DC gain. After removing the origin factor, the remaining denominator must pass a strict Routh-Hurwitz stability check both before and after frequency normalization. An inconclusive pivot produces a card diagnostic. The filter states add no independent noise sources.

Use `TD=duration` on a linear, VALUE, POLY or TABLE E/G card to delay its output. For example, `Ebuf out 0 in ref 2 TD=37p` produces twice the differential input from 37 ps earlier. The duration can be a nonnegative constant expression using instance parameters. Zero delay uses the ordinary source stamp. A VALUE law such as `E1 out 0 VALUE = {2*v(in)} TD=37p` can read node voltages and branch currents. TABLE options can follow the delay. The ngspice-47 verification path rejects E/G cards with an explicit `TD`.

With `--typed-vams`, each positive-duration `absdelay(u, td)` call has its own solver history. Both forms preserve in-flight samples in analog disk checkpoints. Smooth typed current and charge laws also support restart when the duration is zero. Restart requires the same law and tap durations.

## DC list sweeps

Use `.dc SRC LIST value ...` to sweep one independent voltage or current
source in volts or amperes. Supply at least one finite value. SPICE suffixes
and braced parameter expressions work, including `.dc Iload LIST 0 1m {imax / 2}`.
Names and keywords are case-insensitive. Zams evaluates the list for each
corner and follows it in order, including repeats and reversals. A switch
can retain its previous state on the return leg.

Run the [divider](divider.sp) from the examples directory.

```sh
zams dc --netlist divider.sp --probe 'v(out)'
```

The card `.dc Vin LIST 0 {peak} {peak} {peak / 2} 0` with `peak=2` produces
five rows on stdout. Both visits to 2 V appear in the table.

```csv
source_value,v(out)
0,0
2,1
2,1
1,0.5
0,0
```

Use `--source Vin --start 2 --stop 0 --step -0.5` together to override
the deck sweep with a descending grid. This keeps the falling crossings
required by the divider measurements. For two stepped sources, use
`.dc SRC1 START1 STOP1 STEP1 SRC2 START2 STOP2 STEP2`. The first source
varies fastest. For combinations of parameters, see [corner rows](#correlated-corner-rows).

## FIND, WHEN and DERIV measurements

Start a card with `.meas` or `.measure`, the analysis (`tran`, `dc` or `ac`)
and a result name. The coordinate is time in seconds, the swept source
value or frequency in hertz, respectively. Use `V(node)`, `V(p,n)` or
`I(branch)` for a signal. A crossing can use a different signal from the
one being measured.

SPICE measurement values accept unit labels such as `V`, `A`, `s` and `Hz`,
including inside expressions. For example, `500mV` and `0.5V` select the
same threshold. Scales are case-insensitive, so `M` means milli and
`MEG` means mega. Unknown suffixes cause a parse error.

```spice
.meas dc first FIND V(out) AT=1
.meas dc back WHEN V(out)=750m FALL=1
.meas dc gain DERIV V(out) WHEN V(in)=1 FALL=1
.meas tran sample FIND V(out) WHEN V(in)=1 RISE=1
.meas tran last_edge WHEN V(out)=250m CROSS=LAST
.meas tran slew DERIV V(out) AT=3n
```

| Operation | Result in [divider.sp](divider.sp) |
| --- | --- |
| `FIND signal AT=x` | `first` is 0.5 V on the first pass through a 1 V input. |
| `WHEN trigger=level` | `back` is the input bias, 1.5 V, where the output falls to 0.75 V. |
| `DERIV signal WHEN trigger=level` | `gain` is +0.5 V/V. Both voltages decrease on the return leg. |
| `FIND signal WHEN trigger=level` | `sample` is 0.5 V on the rising ramp. |
| `WHEN trigger=level CROSS=LAST` | `last_edge` is 3.5 ns on the falling ramp. |
| `DERIV signal AT=x` | `slew` is −5 × 10⁸ V/s at 3 ns. |

`WHEN` defaults to `CROSS=1`. Choose `RISE=N`, `FALL=N` or `CROSS=N` for
a positive one-based count or use `LAST`. Direction follows the trigger
in sample order. Reaching the threshold from one side counts once, even
if the signal stays there. `TD=x` excludes crossings below coordinate `x`
before counting. For example, `WHEN V(out)=250m TD=2n` skips the early
rising edge in the transient.

For these probes, `zams sim` interpolates linearly between accepted
solver endpoints. DC and AC use adjacent sweep points. `DERIV` returns
the local slope with respect to the analysis coordinate. At a shared
endpoint the incoming segment takes precedence. For transient and AC
`DERIV AT`, an endpoint one floating-point step from the requested
coordinate counts as a match. This accommodates rounding when computing
pulse corners and sweep frequencies. A single sample or
repeated copies of that sample cannot establish a slope. A jump can
trigger a crossing, but its derivative is unresolved. A missing crossing
fails an ordinary analysis. In `zams mc --analysis dc` the trial is marked
`unresolved`.

Read the named values on stderr. To get just the transient report on
stdout, run `zams sim --netlist divider.sp --json-out -` and read
`measurements`. A deck with `.meas tran` can run without a CLI probe.
See also [measurements on recordings](#offline-measurements-fourier-harmonics-and-soa).

`zams dc` evaluates measurements in both probe and device-table output.
Each outer bias or data row starts fresh. Without an inner source sweep,
the row provides a single sample at `AT=0`. For `AVG`, `RMS` and `INTEG`,
each traversal contributes its absolute change in source value inside
the window. A return leg adds length and a repeated bias adds none.

`MIN`, `MAX`, `AVG`, `RMS` and `INTEG` accept `FROM` and `TO`. Transient
windows start at the `.tran` output start time by default. Use `FROM=0` to
include startup.
Each interval contributes only its overlap with the window. An instantaneous
jump contributes zero area. A window touching the trace at just one point
has zero integral and no average. This includes `FROM=TO` within the sampled
range and windows containing the only sample of a trace. A disjoint window
leaves `INTEG` unresolved. Decreasing transient timestamps invalidate both
`DERIV` and `INTEG`.

For delay between two events, use `TRIG ... TARG`. Delay is the signed
target time minus the trigger time, even for two events inside one sample
interval.

```spice
.meas tran delay TRIG V(in) VAL=0.5 RISE=LAST TD=2n TARG V(out) VAL=0.5 FALL=LAST
.meas tran remaining TRIG V(out) VAL=0.5 CROSS=LAST TARG AT=10n
```

Each side independently selects a crossing using the same rules as `WHEN`.
In `delay`, only the input rise must occur at or after 2 ns. The last
output fall can precede it, giving a negative delay. Either side can use
`AT=x` within the sampled range, including its endpoints. If a side has
too few crossings or its `AT` falls outside the range, the error identifies
the unresolved side or sides.

Create fresh checkpoints for runs with `TRIG ... TARG` or signal `AVG` and
`INTEG` measurements. Older checkpoints lack the fractional event offsets
and scaled sums needed to resume these calculations.

For AC `vdb` and `idb` crossings and `FIND` values, an interval with a zero-magnitude endpoint uses linear magnitude interpolation. Intervals with two finite dB values use linear interpolation in dB.

## Transient verification with ngspice

Run this example with ngspice installed and [divider.sp](divider.sp) in
the current directory.

```sh
zams sim --netlist divider.sp --probe 'v(out)' --verify-ngspice \
  --atol 1e-6 --rtol 1e-3 --json-out -
```

`--verify-ngspice` requires a `.tran` analysis and at least one `--probe`.
Zams compares every emitted sample of each requested voltage or current
against ngspice at the same time, for every sweep point. The default grid
uses print times and the stop time. Add `--wave-out run.xwf2 --wave-grid accepted`
to check the initial bias and accepted endpoints of a fresh run.
Use the print grid to verify a fresh UIC run because ngspice starts its
UIC output after time zero.

A sample passes when `abs(value - reference) <= atol + rtol * abs(reference)`,
where `reference` is the ngspice value. The default `--atol` is `2e-3` V
for voltage and `1e-9` A for current. An explicit value applies to all
probes. `--rtol` defaults to `1e-3`. Both options require verification and
finite, nonnegative numbers. Set `--rtol 0` for an absolute limit alone.
A mismatch exits with an error giving the time, probe and both values.

Use `--osdi-dir DIR` or set `ZAMS_OSDI_DIR` to an absolute bundle path
to select `DIR/local/bin/ngspice`. With no explicit bundle, Zams checks
the default bundle and then absolute directories on `PATH`. For OSDI
models, use a compatible build such as the [ngspice-47 toolchain](../../../docs/provenance.md#base-toolchain).
Verification requires deterministic transients. Disable transient noise
and use a deck that ngspice can run. In-process `--typed-vams` devices
and E/G sources with explicit `TD` are unsupported.

## Fourier analysis

A `.four` card measures one or more voltages or branch currents over the last complete period ending at the transient stop time. For example, these cards measure the first nine harmonics of a 1 kHz signal.

```spice
.tran 100u 2.125m
.four 1k V(out,ref) I(Vin)
```

`zams four --netlist amp.sp` integrates the accepted dense steps using Hermite quadrature. `zams fft --netlist amp.sp` samples the same window on a uniform grid for a radix-2 FFT. Both commands accept `--harmonics N` and `--format csv|json`. A deck with only a `.tran` card can select a signal with `--fundamental 1000 --probe 'v(out)'`.

With PULSE or PWL sources, switching harmonics above the FFT grid's Nyquist frequency can fold into the reported bins. `zams fft` checks these bins against Hermite quadrature on the same solver steps. If a phasor differs by more than one part per million plus a roundoff allowance, the command reports the integrated spectrum and its THD.

Harmonic zero is the signed mean. Each higher row reports peak amplitude and phase in degrees, referenced to a cosine at the start of the window. THD in percent is 100 times the root-sum-square of harmonics 2 through N divided by the fundamental amplitude. With only one harmonic, THD is zero for a resolved fundamental. The print interval can be coarser than the analysis grid.

For transient `four` and `fft`, the AC excursion is the largest observed absolute change from the signal at the start of the window. When the excursion is positive and the initial fundamental is at most one part per million of it, a deterministic run remeasures the fundamental at uniformly spaced solved points. Noisy runs keep the original projection. Both commands report undefined THD if the final fundamental is at or below `64 × f64::EPSILON × excursion` (about `1.42e-14` times the excursion). A sub-ppm fundamental above that floor can yield very large THD. For example, a filtered frequency doubler can leave a small numerical residual that varies with the transient step.

`sim` also executes deck `.four` cards and includes each spectrum in its `--json-out` report. A restarted run needs checkpoint coverage from the start of the Fourier window.

## Spectre input

Pass an unencrypted `.scs` file to `--netlist`, or start the deck with
`simulator lang=spectre`. Save this example as `ratio.scs`. It produces 1 V at `out`.

```spectre
simulator lang=spectre
parameters unit=1k
subckt divider (p q)
  parameters ratio=2
  top (p q) resistor r=ratio*unit
  bottom (q 0) resistor r=unit
ends divider
supply (in 0) vsource dc=3
I0 (in out) divider
run tran step=1n stop=10n
```

```sh
zams sim --netlist ratio.scs --probe 'v(out),i(supply)'
```

Spectre ground is `0`. If you declare top-level globals, start the first
`global` card with `0`. For example, `global 0 vdd` shares `vdd` across cells.
The CLI rejects `global gnd` and ordinary nets named `gnd` in any case.
A subcircuit formal named `gnd` binds to the terminal supplied by the caller.

The reader accepts R/C/L primitives, diode models, and independent voltage
and current sources with DC, pulse, sine, or PWL waveforms. A named `dc`
analysis requests an operating point or a source sweep with `dev`, `start`,
`stop`, and `step`. Transient analysis accepts `stop`, `step`, `start`, and
`maxstep`. When `step` is omitted, the print interval defaults to `maxstep`
if supplied, otherwise to `stop/1000`.

Use `include "models.scs" section=tt` to select a `section tt` /
`endsection tt` block. Nested include paths resolve from the file containing
each include. A plain include can supply shared parameters, models, and
subcircuits. Instances can precede declarations. The shared IR folds names
to lowercase, so use consistent spelling for identifiers. The scale factor in `1M` means one
million, while `1m` means one thousandth. Lengths can carry units such as `1um` or `130nm`. Use `simulator lang=spice` and `simulator lang=spectre` to switch syntax within a file. Case-colliding parameter declarations, repeated analyses of the same kind, and the Spectre XOR operator `^` produce errors.

A structural `if (condition) { ... } else { ... }` can use parameters.
Declare top-level parameters before the condition. A subcircuit evaluates
the condition for each call using its local defaults and overrides. The reader
skips conditions in inactive branches. Each active `inline subckt` body
must contain exactly one primary instance named after the cell.

A declared model or subcircuit takes precedence over a built-in keyword in
the master position. For example, `dut (in 0) pz` uses the model declared
by `model pz diode is=2p`. A second top-level DC sweep in the same analysis
group raises `duplicate dc analysis`. Use a second axis on one sweep for a
nested source scan.

### Correlated corner rows

A named Spectre paramset supplies one combination of parameter values per row.
Use a top-level sweep around a `dc`, `tran`, `ac`, `stb`, `noise` or `sp` analysis to select it.

```spectre
parameters supply=1.2 load=2k
corners paramset {
    supply load
    1.2    2k
    0.95   3k
}
sw sweep paramset=corners {
    bias dc
}
```

The equivalent HSPICE deck can use the same two rows.

```spice
.data corners supply load
1.2  2k
0.95 3k
.enddata
.dc data=corners
```

For a transient, use `.tran 1n 10n sweep data=corners`. Output starts with
the zero-based `corners` index, followed by `supply` and `load`. Each row
runs its entire inner sweep, including duplicate rows. Inner `.step` values must be independent
of the row columns. To sweep a single
declared top-level Spectre design parameter, use a header such as `sw sweep param=load values=[2k 3k] {`.

### Spectre Monte Carlo

The [statistical divider](divider.scs) uses two instances of a 1 kΩ leg
across a 1 V supply. Its `statistics` block combines a shared shift with
correlated local variations.

```spectre
parameters r=1k
statistics {
    process { vary r dist=gauss std=5 percent=yes }
    mismatch {
        vary r dist=gauss std=1 percent=yes
        correlate dev=[upper lower] param=[r] cc=0.8
    }
    truncate tr=3
}
```

```sh
zams mc --analysis dc --netlist divider.scs --probe 'v(out)' --runs 1024 --seed 42 --variation all
```

| `--variation` | Draws in each trial |
| --- | --- |
| `process` | Both legs share the same resistance. The midpoint stays at 0.5 V. |
| `mismatch` | Each leg varies around 1 kΩ. The two draws have the specified correlation before truncation. Remove `correlate` for independent draws. |
| `all` (default) | Apply process first, then center each leg's mismatch on the process sample. The shared scale cancels in this divider's voltage ratio. |

A parameter alias such as `unit=r` carries the process draw through a call such as `upper (top out) leg r=unit`. Each leg still draws its own mismatch. A literal or arithmetic argument such as `r=2k` or `r=unit+0` supplies a fresh nominal value for the leg's process variation. An expression such as `ohms=2*r` uses the caller's sampled `r`, including mismatch, before applying any variation on `ohms`. A nested subcircuit reading a process-only parameter such as `bias=1+dv` inherits the enclosing instance's value, including its mismatch on `dv`.

Specify one `vary` per parameter per group. Widths must be nonnegative.
With `percent=no` (default), `dist=gauss std=10` gives an additive standard
deviation of 10 and `dist=unif N=10` gives a uniform half-width of 10.
With `percent=yes`, both widths scale by the absolute center divided by
100. For `dist=lnorm`, the center must be positive and `std` is the
standard deviation in natural-log space. `std=5 percent=yes` gives a log
width of 0.05 regardless of the center.

### Correlation and truncation

- `correlate param=[p q] cc=0.8` inside `process` or directly inside
  `statistics` correlates two process parameters. Inside `mismatch` it
  correlates two parameters within each instance, as in [acmatch.scs](acmatch.scs).
- `correlate dev=[upper lower] param=[r] cc=0.8` inside `mismatch` or
  directly inside `statistics` correlates the same parameter across
  instances. Omit `param` to select all mismatch parameters. Use dotted
  instance paths for nested calls. The `process` group rejects `dev`.
- Use at least two distinct names in the list being correlated. Only
  Gaussian and lognormal laws support correlation. `cc` must be in
  `[-1, 1]` and may depend on a top-level parameter or sweep value.

Each statement sets the coefficient for every pair in its list. Overlapping
lists build one matrix, with zero for unspecified pairs. The matrix must be
positive semidefinite. For lognormal laws the coefficient applies in
natural-log space.

`truncate tr=3` bounds the underlying Gaussian draws at ±3 standard
deviations. The default is 4. A group limit overrides the surrounding
`statistics` limit. Use `truncate tr=-1` to disable truncation. Zero is
invalid. Uniform draws already have bounded support.
Finite truncation redraws the whole correlated vector whenever a member
exceeds its limit, so tight cutoffs can change the observed correlation.
If a vector exhausts one million candidates, the CLI reports a truncation error.

### DC mismatch

Run `zams dcmatch --netlist divider.scs`. Its `offset (out 0) dcmatch`
card gives a nominal 0.5 V and a projected standard deviation of about
1.58 mV. For a branch current, replace the card with
`supply dcmatch oprobe=bias porti=1`. The CLI accepts a single named
readout at each sweep point. `--probe 'v(out,ref)'` or `--probe 'i(bias)'`
overrides it.

Each row gives the signed output change per standardized mismatch draw.
A draw that affects a scoped compact model and a load contributes through
both devices. With sensitivity vector `s` and declared correlation matrix
`R`, the variance is `sᵀ R s`. The signed row contributions sum to that
variance. Gaussian widths are measured before truncation. To compare with
`zams mc --analysis dc --variation mismatch`, use small widths and
`truncate tr=-1` for untruncated trials.

### AC mismatch

Run `zams acmatch --netlist crates/zams-cli/examples/acmatch.scs --format json`
to project correlated resistor and source-phase variation through an RC pole.
The card `spread (out 0) acmatch values=[100 pole 10k]` selects the output and
frequencies. A SPICE deck can supply a `.ac` grid and select its output with
`--probe 'v(out,ref)'` or `--probe 'i(Vsense)'`.

Each row gives one draw’s signed real and imaginary sensitivity. At each
frequency the rows repeat the nominal phasor, its 2×2 covariance in squared
output units, and the RMS complex error (the square root of the trace).
`sigma_mag`, `sigma_db`, and `sigma_phase_deg` are first-order standard
deviations. An exact nominal null leaves these three fields empty in CSV
and `null` in JSON. The Cartesian covariance and RMS still apply.

### Paired AC mismatch

For a differential amplifier, run
`zams acmatch --netlist ota.sp --probe 'v(out)' --cmrr Vp,Vn`.
The output phasor is the common-mode transfer divided by the differential
transfer. The input weights are (1, 1) and (0.5, −0.5). Use
`--psrr Vdd,Vp,Vn` for supply leakage, or `--psrr Vdd,Vin` for a single
signal source. Use `--num-source Vq --den-source Vi` for two unit drives.
All modes replace deck AC excitations and share the same bias and draws.

`rejection_floor` is linear, |denominator| divided by the root mean square
numerator including its nominal value. Perfect rejection leaves it empty.
A zero denominator fails the sweep. For a nonzero ratio, `iq_gain_db` and
`iq_phase_error_deg` measure imbalance relative to a unit ratio leading by
90°. Their spreads are `sigma_db` and `sigma_phase_deg`.

### Transient and stability mismatch

Run `zams tranmatch --netlist chain.sp --probe 'v(out)' --threshold .6 --direction rising`
for the first rising crossing. Append `--trigger 'v(mid)' --trigger-direction falling`
for the signed propagation delay. Both crossings share one TR-BDF2 recording
from zero through the `.tran` stop time, with the maximum step from the deck.
At inductive startup the solver projects the circuit to its outgoing state
and retains the DC bias for sensitivities. If the projection changes the state
beyond the absolute tolerance, error control refines the nominal mesh to resolve
fast responses. The sensitivity calculation holds the recorded mesh fixed.
Each occurrence count starts at one. The DC mismatch table
layout applies with time in seconds and variance in squared seconds.

Run `zams stbmatch --netlist loop.sp` with a card such as
`.stb Vloop dec 10 10k 3g` and a zero-volt series probe. The bidirectional
Tian sweep reports nominal and sigma for unity gain frequency, phase margin
and gain margin. Missing crossings leave both fields empty in CSV or null
in JSON. Choose a grid dense enough to resolve the first crossings.

### Small-signal transfer functions

Run `zams xf --netlist filter.sp` with a card such as
`.xf V(out,ref) DEC 10 1k 100meg`. The corresponding Spectre analysis is
`gain (out ref) xf start=1kHz stop=100MHz dec=10`. A single output node
uses ground as its reference. Use `--probe 'v(out,ref)'` to override the
output and `--start`, `--stop`, `--points` and `--scale` to select a grid.

As with `tf`, `gain (stage.mid 0) xf freq=1k` reads node `mid` inside instance `stage`. Use `stage%2emid` to select a local node whose name contains a literal dot.

Each frequency has one row per source. Voltage sources and RF ports use a
unit voltage drive (V/V), with the port voltage defined open circuit. Current
sources use a unit current from positive to negative (V/A). Real and imaginary
gain, magnitude and phase in degrees use the deck's DC operating point and
are independent of source AC magnitude and phase. Use `--format json` for the
same columns and rows in JSON.

### RF ports and Touchstone networks

```sh
zams sp --netlist crates/zams-cli/tests/sp/lattice.sp --touchstone filter.s2p
```

A SPICE port such as `P1 in 0 port=1 z0=50 dc=0.8` applies a DC Thevenin
bias and a real reference impedance. Use `.sp dec 10 1meg 1g`
for a decade sweep. The equivalent Spectre cards are `input (in 0) port
num=1 r=50 dc=0.8` and `sweep sp start=1MHz stop=1GHz dec=10`. Reference
impedances default to 50 Ω. Port numbers start at one. Both syntaxes accept
`num`, `port` or `portnum` for the number and `r` or `z0` for the impedance.
Specify each quantity only once. An explicit Spectre
`ports=[input output]` list selects the measurement ports in the given order. Selected ports have noiseless reference
terminations. Each unselected port contributes thermal noise from its termination
at the deck temperature and retains its DC bias.

The table reports rectangular S parameters and, for a two-port, matched NF and
NFmin in dB, Rn in ohms, complex Γopt, Rollett K, |Δ|, μ and μ′. Port one
is the input. The noise reference is 290 K at every deck temperature. Use
`.temp 16.85` in SPICE to run the DUT at that temperature. A trailing `0`
on the SPICE sweep, or `donoise=no` on a Spectre sweep, omits noise metrics.
Explicitly enabling noise requires exactly two selected ports. All SP
frequencies must be positive, including entries in a Spectre `values` list.

`--touchstone-format RI|MA|DB` selects the file encoding. RI preserves every
binary64 component on readback. MA and DB use degrees. An exact zero magnitude
is written as −8000 dB in DB files and decodes to zero in binary64. Touchstone
export uses a common reference resistance and one frequency sweep per file.

Import a passive channel with one positive and one negative terminal per port.

```spice
Ychannel in inp_ret out out_ret nport file="models/Channel.s2p"
```

The Spectre equivalent is `channel (in inp_ret out out_ret) nport file="models/Channel.s2p"`.
Append `m=2` in either syntax to connect two identical channels in parallel.
The finite positive multiplier combines with enclosing instance multipliers.
The simulator divides each reference impedance by the resulting factor and
keeps the fitted scattering matrix unchanged.

Paths resolve relative to the file containing the instance. Both forms accept
`.s1p` through `.s16p`. Legacy files use S11, S21, S12, S22 for two ports
and row-major order for larger networks. Version 2.0 files can specify
`[Reference]` values and the two-port data order. S, Y and Z data can use RI,
MA or DB encoding. Legacy Y and Z values are normalized. Version 2.0 Y and Z
values are in siemens and ohms.

DC, AC, SP, STB, HB and transient share a fitted power-wave model. Supply a DC
sample or enough low-frequency data to resolve the DC response. A single real
matrix represents a frequency-independent network. The fit checks relative
RMS scattering error across the supplied frequencies against −60 dB. Passive
noise uses the Bosma covariance at the deck temperature.

For an ideal delay line in Spectre, use
`wire (in inp_ret out out_ret) tline z0=50 td=1n`. The native T element also
accepts electrical length as `f` and optional `nl`.

For a distributed SPICE line, use `Owire in inp_ret out out_ret cable` with
`.model cable LTRA (R=10 L=250n G=0 C=100p LEN=1)`. The four numeric
`--parasitics` pin indices follow the terminal order on the O card.

### Coupled transmission lines

HSPICE W lists the near-end signals and their return, then the far-end signals
and their return. For example, this 10 cm pair uses per-metre matrices.

```spice
Wlink in1 in2 ref1 out1 out2 ref2 RLGCMODEL=pair N=2 L=0.1
.model pair W MODELTYPE=RLGC N=2
+ Lo=250n 40n 250n Co=100p -10p 100p
```

Supply the lower triangle in row order or a full symmetric matrix. Optional
`Ro`, `Go`, `Rs` and `Gd` default to zero. A positional W switch uses
`Wname p n Vcontrol model [ON|OFF]` and a `CSW` model. P cards define RF ports.

Spectre lists both ends of each signal conductor followed by both returns.
Coefficients can appear on the instance or on a named model.

```text
wire (in1 out1 in2 out2 ref1 ref2) pair len=0.1
model pair mtline n=2 l=[250n 40n 250n] c=[100p -10p 100p]
```

OP, AC, XF, SP, STB, noise and HB evaluate the distributed RLGC response.
Lossless transient analysis connects one ideal delay line per mode for one
through four signal conductors. Lossy coupled lines use a passive scalar line
for each mode when the per-unit-length matrices share a modal basis. Incompatible
loss matrices report `RLGC-NONMODAL`. Skin and dielectric loss require a passive
fit. Analog checkpoints preserve the modal histories and waves in flight.

Use `zams sp --netlist pair.sp --mixed-mode` or add `mode=mm` to the SP sweep.
The table includes complex Sdd, Sdc, Scd and Scc for adjacent pairs of
selected ports. The first port in each pair has positive differential polarity.
Both ports of a pair must have the same reference impedance. For example,
`scd21_re` and `scd21_im` give the common wave leaving pair 2 for a unit
differential wave incident on pair 1. Touchstone v1 export uses physical ports.

### Single-tone harmonic balance

Run `zams hb --netlist amp.sp --fund 1meg --harmonics 9 --probe 'v(out,ref)' --format json`
on a deck driven by a sinusoid at 1 MHz. A SPICE `.hb 1meg 9` card or Spectre
`tone hb fundfreqs=[1M] maxharms=[9]` supplies the same grid. Command-line
values override the card. HB accepts 1 through 31 harmonics and defaults to
9. The spectrum gives signed DC, peak harmonic amplitudes, cosine-reference
phase at source time zero, and THD in percent. Memoryless OSDI devices,
Touchstone nports, ideal T lines and distributed O lines use the same circuit
assembly as the other analyses.

For conversion gain, add `--pac 1.25meg --source Vin` to the HB command.
This applies a unit probe at 1.25 MHz and reports the complex response,
magnitude, gain in dB, and phase at each signed frequency `1.25 MHz + h*FUND`.
Use `--sideband -2` to select one row. A Spectre card such as
`mix hbac start=1.1M stop=1.3M lin=2 maxsideband=2` selects the same
analysis and reports five sidebands at each of three probe frequencies.
Use `--spectrum` to read the HB spectrum and THD from the same deck.
A deck can supply the probe through Spectre `pacmag` and `pacphase` or SPICE
AC phasors. With one active source, gain is relative to its magnitude.
With multiple active sources, the table reports their combined complex response
and leaves the gain field empty. JSON uses `null` for undefined or infinite dB.

For a DC-biased two-port amplifier, run
`zams rf --engine hb --netlist amp.sp --p1db --rs 50 --rl 50 --fund 1meg --harmonics 15 --format json`.
Each power step and bracket refinement uses the HB fundamental. The output
reports available input power and delivered output power in dBm at the
1 dB gain-compression point. Add `--ip3 1.25meg` to report per-tone IIP3
and OIP3 in the same sweep. Both engines apply half the peak Norton current
at positive F2 and measure the mixing product at F2 − 2 F1. The HB grid
requires at least two harmonics. Two successive small-signal points must
show an IM3 power slope within 0.1 dB/dB of 3 and intercepts within 0.05 dB of each other. Overlapping HB probe grids
(`2*F2 = m*F1` for integer `|m| <= 2K`) produce an aliasing error.

### Modulated carrier envelopes

For a lumped PA with two RF ports, apply a burst at port 1 and read the
differential voltage at port 2. This example uses a 100 MHz carrier, 20 ns
slow-time spacing, and a 100 ns rise and fall.

```sh
zams rf --engine envlp --netlist pa.sp --fund 100meg --harmonics 13 \
  --pin-dbm -15 --dtau 20n --pulse 20n,100n,100n,200n,1u --points 51
```

For a deck with a SIN source and an `.hb` card, the equivalent HB mode also
accepts sampled IQ. Each row of `drive.csv` contains an in-phase gain and a
quadrature gain, separated by a comma, with no header.

```sh
zams hb --envelope --netlist resonator.sp --probe 'v(tank)' --dtau 2u --iq @drive.csv
```

A unit sine becomes `I*sin(2πft) + Q*cos(2πft)`. DC offsets and relative
source phases are preserved. For sinusoidal AM, use `--am DEPTH,FM[,DEG]`
and `--points N`. The first sample initializes a stationary HB orbit.
Use a zero first gain for a burst that starts from DC bias. Subsequent samples
advance stored charge on a uniform grid of at least two carrier periods.
The output includes signed DC and the real and imaginary parts of each
cosine-referenced peak harmonic at every slow-time sample.

For a long idle interval, give the adaptive solver a stop time and a continuous
real gain. PWL times are in seconds, strictly increasing, and may use SPICE
suffixes. The gain interpolates linearly and holds the first and last values
outside the knot interval. A headerless two-column file works as `--pwl @burst.csv`.

```sh
zams rf --engine envlp --adaptive --netlist pa.sp --fund 100meg --harmonics 13 \
  --pin-dbm -15 --dtau 20n --max-step 100n --stop 10u \
  --pwl '1.11u,0;3.11u,1;3.61u,1;5.61u,0'
```

Adaptive output uses the accepted slow times, including pulse or PWL corners
and the exact stop. `--dtau` sets the initial step. `--min-step` sets the
retry floor and `--max-step` limits growth across smooth intervals.
`--atol` and `--rtol` control error in the phase-sampled charge (flux for
inductor rows). The work summary on stderr counts accepted steps, rejected
attempts and total HB linear solves, including initialization and retries.

A named Spectre card can supply the adaptive grid and controls. For example,
use this card with `zams rf --engine envlp` and the same `--pwl` drive.

```spectre
burst envlp fund=100M harms=13 stop=10u step=20n maxstep=100n
```

The single-carrier subset accepts `fund`, `fundfreq` or `fundfreqs`, and
`harms`, `harmonics` or `maxharms`. Scoped parameters may set numeric fields.
`stop` is required. Optional controls include `step`, `minstep`, `maxstep`,
`abstol` and `reltol`. Explicit CLI values take precedence.

### Two-tone harmonic balance and blocker compression

Use `zams hb --netlist mixer.sp --tones 1g,1.025g --probe 'v(out)'` with two
SIN sources. Equivalently, pass `--fund 1g --fund2 1.025g`. Each spectrum row
contains the integer indices, signed frequency `k1*F1+k2*F2`, and a
cosine-referenced peak phasor. DC is signed. The conjugate of each non-DC row
gives the opposite indices. The total order `|k1|+|k2|` defaults to 5 without
an HB card. Set it with `--harmonics` (1 through 7). Frequencies that coincide
inside the retained lattice report an error.

Add `--pac FC` to drive a small signal at FC and measure its complex response
at `FC+k1*F1+k2*F2`. Use `--pxf FC` to measure transfer from sources at those
signed frequencies to the output at FC. Both readouts report the full signed
lattice in (k1,k2) order. Use `--sideband 1,-1` for a single mixing product.
The shifted probe grid must be disjoint from its complex conjugate.

Spectre can supply both pumps, a rectangular harmonic grid, and the readout.
For example, these cards measure the transfer from the named source to
`out` at 123 MHz for input sideband (1,−1).

```spectre
pump hb fundfreqs=[1G 1.025G] maxharms=[3 2]
xf1 (out 0) qpxf freq=123M iprobe=vin refsideband=[1 -1]
```

For a forward sweep, use `ac1 (out 0) qpac values=[123M 127M]` with
`pacmag` and optional `pacphase` on the input source. On either readout,
`maxsideband=N` limits total order and `maxsideband=[A B]` limits the two
indices independently. CLI probe, source, sideband and sweep options
override their card values.

On a DC-biased two-port deck, use
`zams rf --engine qphb --netlist lna.sp --f1 1g --ip3 1.025g --rs 50 --rl 50`.
Both finite tones deliver the same available input power. Each row reports
fundamental and intermodulation powers into the load. The lower and upper IM3
products have indices (2,−1) and (−1,2) when F1 < F2. IM5 uses (3,−2) and
(−2,3). Intercepts first appear at the second qualifying small-signal point
on each side. The unsuffixed intercept columns refer to the lower carrier.

Add `--blocker --wanted-dbm -50` to measure gain loss at F1 with the wanted
power held fixed while F2 power varies. For a blocker-only sweep use
`--blocker 1.025g`. Positive compression is the wanted output power loss
in dB relative to the same wanted tone alone. Use `--start-dbm`, `--stop-dbm`
and `--step-db` to set the per-tone or blocker input power grid.

The `rf` tests in `pdk_certification` run the SG13G2 and Sky130 LNA decks at
1, 2 and 3 GHz. They check forward gain against ngspice-47 and the noise
parameters against separate input-referred voltage-noise sweeps with three
source impedances. SKY130 uses ngspice-47’s native BSIM4 as the reference
for both analyses. The 0.05 dB limit applies separately to `.noise` with
flicker and `.sp` with white noise. At 1 GHz the matched SKY130 `.sp`
noise figure is about 2.21 dB.

### Small-signal analyses and model cards

This Spectre deck drives an RC filter with a 90-degree AC voltage. Run it with
`zams ac --netlist filter.scs --probe 'v(out)'` or
`zams noise --netlist filter.scs`.

```spectre
simulator lang=spectre
drive (in 0) vsource dc=0 mag=1 phase=90
R1 (in out) resistor r=1k
C1 (out 0) capacitor c=1n
response ac start=10Hz stop=1MHz dec=10
thermal (out 0) noise start=10Hz stop=1MHz dec=10 iprobe=drive
```

For stability analysis, place a two-terminal `iprobe` in series with the loop.
For example, `sense (p n) iprobe` and `loop stb probe=sense start=1 stop=1M dec=10`
select the directed probe used by `zams stb`. The frequency cards also
accept `lin` and `log` step counts, `step` increments, `values=[...]` and
single-frequency `freq`. Spectre `lin=2` and `log=2` each divide the sweep
into two steps, giving three frequencies including the start and stop values.

Level-one cards such as `model nch mos1 type=n vto=0.4 kp=200u` use the
built-in four-terminal MOS device. Instances accept `w`, `l` and the parallel multiplier `m`. For a native
compact model, pass its library with `--osdi` and use its descriptor as the model
type. For example, these cards use the PSP103VA descriptor in `psp103.osdi`.

```spectre
channel (d g s b) nch w=1um l=130nm
model nch psp103va type=n
```

Model and instance parameters bind in their declaring scope. Model declarations
can follow their instances and can come from a selected library section.

### Alternate runs and file waveforms

In a SPICE deck, each top-level `.alter [title]` starts a case based on the
original circuit. A matching element, model or subcircuit replaces the base
definition. A new name adds a definition. Each case runs its own sweeps with
fresh solver state. The numeric `alter` output column identifies the base as
zero and the alternates in deck order. An empty section, including a trailing
`.alter`, repeats the base sweep with its own number. A `.param` override
applies only to its case, including expressions in inherited `.step` cards.

To change an instance, supply its complete card, including the terminals.
For example, `X1 out cell gain=3` sets the `gain` parameter on `cell`.
The CLI reports unknown or repeated subcircuit arguments at the edited card.

Spectre `alter` and `altergroup` build on the preceding case. Selecting a new
section of the same library replaces its entire expansion in place, including
declarations from nested includes. A section switch accepts parameters, models
and simulator options. An instance override must preserve its name, master and
ordered terminals.

```spectre
simulator lang=spectre
include "corners.scs" section=mos_tt
parameters bias=0.55
drive (gate 0) vsource dc=bias
supply (rail 0) vsource dc=1.2
load (rail out) resistor r=3k
mos (out gate 0 0) sg13g2_lv_nmos_psp w=0.5u l=0.13u
ttPoint dc
fast altergroup {
  include "./corners.scs" section=mos_ff
  parameters bias=0.60
}
ffPoint dc
cold alter param=temp value=-20
coldFfPoint dc
```

Here the last operating point uses the FF models, a bias of 0.60 V and a
temperature of −20 °C. A scalar `alter` also accepts `dev=name` or `mod=name`
with `param` and `value`. Analyses interleaved with changes run in their lexical
epoch. When the deck specifies analyses only in the base case, the CLI repeats
them for each change. The `alter` column retains the epoch's zero-based ordinal.

For `op`, `dc`, `ac`, `noise`, `stb` and `tf`, `--threads N` sets a budget of
1 through 20 deck or frequency workers (default 20). Each worker elaborates
and solves one deck point at a time. A single-point AC, noise or STB run can
use the budget for frequencies. Sweep rows and measurement reports follow deck order at every
worker count.

`zams dc --parallel-dc on` (the default) uses workers for independent deck
points first. With a single deck point, the solver can use the budget within
each bias solve. The source values always run in order so a reversing sweep
retains switch hysteresis. Use `--parallel-dc off` for a serial reference.
Specifying either mode prints the deck and solver worker budgets on stderr.

### Piecewise-linear voltage and current sources

Inline `PWL` takes one or more time/value pairs. All numbers must be finite.
Times must be nonnegative and strictly increasing. The source interpolates
linearly between points and holds the first and last levels outside the list.

```spice
Vdrive in 0 PWL(0 0 1n 1 3n 0) R=0 TD=2n
```

`TD` delays the waveform once. `R` repeats the part starting at an exact
undelayed time in the list, strictly before the last point. Both options
must be finite and nonnegative. Here the first ramp starts at 2 ns and
repeats every 3 ns. If the last level differs from the repeat level, the
source takes the last level at the endpoint and resumes from the repeat
level immediately afterward.

```spice
Sampled divider
Vdrive in 0 PWL FILE="stimuli/input waveform.txt"
Rtop in out 1k
Rload out 0 1k
.tran 1n 10n
.alter heavier load
Rload out 0 500
.end
```

The corresponding Spectre source is
`drive (in 0) vsource type=pwl file="stimuli/input waveform.txt"`. Voltage
and current sources both accept files. Each row contains a nonnegative time
and a finite value separated by whitespace or a comma. Times must increase
strictly. Blank lines and comments beginning with `*`, `#`, `;` or `//` are
accepted. Paths resolve relative to the file containing the source. The CLI
loads the samples once per file and numeric dialect and shares them across
instances and alternate runs.

## Operating points and peak stress

These examples use a deck that loads its model library with `pre_osdi`. You can also pass the library with `--osdi FILE`.

```sh
zams op --netlist inverter.sp --format json
zams op --netlist inverter.sp --instance Mn --op-info
zams pdk inspect --osdi osdi/psp103.osdi --format json
zams gm-id --netlist inverter.sp --source Vin --start 0 --stop 1.2 --step 0.05
zams soa --netlist inverter.sp --probe 'v(in,out)' --limit 1.3
```

The operating-point table has one row per flattened native instance. Use `--instance NAME` to select a device. `gm-id` also accepts the deck's `.dc` sweep. For a `.op` deck, `dc` without a probe defaults to the operating-point table unless `.option savecurrents` is enabled.

On `op`, `gm-id` and unprobed `dc`, `--op-info` selects the device table even with
`.option savecurrents`. It inserts `model`, `descriptor`, `osdi_version`,
`descriptor_size` (bytes) and `opvar_count` after `instance`. The model is the
selected card, including the geometry bin. The descriptor is the native model
that the solver actually bound. The count includes each declared output once.

`pdk inspect` loads trusted native code without a netlist. It lists the primary
output names, units and descriptions in library and descriptor order. A descriptor
with no outputs has one row with empty output fields. Missing text appears as
an empty CSV field or JSON `null`. Repeat `--osdi` to inspect several libraries.

The loader accepts OSDI 0.5 descriptors of 360, 368 or 400 bytes.
Loaders with `accept` support also recognize the 376-byte layout.
`pdk inspect` reports the byte size and `uses_abstime` for each descriptor.
Library loading errors on stderr include a JSON diagnostic with the path and
a code identifying the failure. Codes include `osdi_load_failed`,
`osdi_unsupported_version`, `osdi_missing_symbol`, `osdi_layout_mismatch` or
`osdi_invalid_descriptor`.

The CLI reports unsupported extensions as individual JSON warnings on stderr
with code `osdi_unsupported_extension`. An `ignored` warning identifies an unused
hook such as `jacobian_values`. For OSDI 0.5, `sim` and `mc --analysis tran` omit
the warning for `accept`, which runs after each accepted step on solvers
that support the hook. `pdk inspect`, `gm-id`, `dc` and `op` report `accept` as
ignored. A `rejected` warning identifies a feature that prevents loading, such
as `transition`. The command then exits with an error and no partial table.

For Verilog-AMS input, `zams compile` and `--vams` emit a source location
(`VAMS-OSDI001`) for the first reachable use of each of `absdelay`,
`transition` and `$discontinuity` in the selected hierarchy. The compiler can
optimize calls away. The loader checks the final descriptor.

For a single SPICE source sweep, `gm-id` uses the following CSV header and the same ordered JSON `columns` array. A nested sweep replaces `source_value` with `outer_value,inner_value`.

```csv
source_value,instance,gm_S,gds_S,vth_V,vdsat_V,cgg_F,region,id_A,gm_over_id_per_V
```

`gm_S` and `id_A` preserve the model's signs. For example, Berkeley BSIM4 reports negative drain current for a forward-biased PMOS. The efficiency column reports `gm / |Id|`, so only the denominator uses the magnitude. Unsupported fields, non-finite results reaching the formatter and ratios at `|Id| <= abstol` appear as empty CSV fields or JSON `null`. A non-finite native variable rejected by the solver fails the sweep before any table is printed.

For PSP103, `id_A` is the model's total drain current (`ide`) in its native polarity convention, and `vdsat_V` is `vdss`. Region 0 denotes cutoff (`vgt <= 0`), region 1 denotes linear operation (`vgt > 0` and `vsat < 0`), and region 2 denotes saturation. Other models retain their native region codes.

The SOA command scans the accepted transient from time zero, including the initial bias. It reports the signed value and time of the largest absolute terminal voltage or branch current, and sets `violated` when its magnitude exceeds the limit. When an explicit time law can have unresolved peaks and every observed value is within the limit, the verdict is `null` with an undecidable warning. An interior extremum in the quadratic dense output triggers a replay with steps at most half the original length and a solve at the candidate time.

## Passive models and geometry bins

A resistor can use a sheet model or a fixed nominal resistance. For example, the following strip has three squares and a resistance of 300 Ω at 25 °C.

```spice
.model strip R(rsh=100 dl=1u dw=0.5u tc1r=0.001 tc2r=1u tref=25)
R1 a b strip l=7u w=2.5u
```

An explicit instance `r=` expression takes precedence over model `res`, followed by `rsh * (l - dl) / (w - dw)`. The deck scale applies to drawn dimensions before subtracting offsets. The temperature multiplier is `1 + tc1 * ΔT + tc2 * ΔT²`, with ΔT measured from `tnom` or `tref`. Instance coefficients override model coefficients. Instance `scale` multiplies the resistance and `m` divides it.

For ngspice/SKY130 HSA models that specify offsets per side, add `.options res2dw=1` to the deck. All sheet resistors then use `rsh * (l - 2*dl) / (w - 2*dw)`. Omit the option or set `res2dw=0` to subtract each offset once. In either mode, `dlr` is an alias for `dl`, and both effective dimensions must be positive.

One pair of double quotes can enclose the entire expression inside braces. In this example, `dw` evaluates to −0.02 µm, so the effective width is 1.04 µm.

```spice
.options res2dw=1
.param tol_m1=0.01u m1_dw=0.03u
.model metal R(rsh=100 dlr=0.01u dw={"-tol_m1/2-m1_dw/2"})
R1 a b metal l=3u w=1u
```

Capacitor models accept `cox`, `capsw` and `w` as aliases for area density `cj`, perimeter density `cjsw` and default width `defw`.


An R or C instance can supply a voltage axis, a temperature axis in kelvins, and one row of measurements per temperature. The resistance table contains ohms and the capacitor table contains charge in coulombs. Both axes ascend. Deck parameters and scale factors work in each vector.

```spice
Rmeasured p n TABLE (0 1) (280 320) (100 105 110 115)
Cmeasured p n TABLE (0 1) (300) (0 2p)
```

For a numbered MOS model family such as `nfet.0`, `nfet.1`, and `nfet.2`, elaboration compares each device's scaled length and width with the visible bins' `lmin`, `lmax`, `wmin`, and `wmax`. It evaluates and emits each selected model body once in its declaring scope. An explicit model name such as `nfet.1` selects that card directly.

The `sky130_288_bin_elaborated_size` test exercises the Sky130 01v8 TT geometry grid offline. Set `ZAMS_SKY130_MODELS` to a SkyWater `sky130-models` checkout to measure the full NMOS and PMOS cards in the same test.

For live PDK certification, set `ZAMS_OSDI_DIR` to the bundle containing `pdk_manifest.json` and run `cargo test --offline -p zams-cli --test pdk_certification`. The check covers 14 stock shared libraries and Berkeley BSIM4. It verifies the manifest hash of `bsim4_ecl.osdi` or builds it offline from pinned sources for older bundles.

For level 54 or 14 MOS cards, including `.lib "sky130.lib.spice" tt`, use the ECL-2.0 descriptor. From the workspace root run

```sh
python3 crates/zams-osdi/pdk/prepare_bsim4_ecl.py "$ZAMS_OSDI_DIR" target/bsim4_ecl.osdi
zams dc --netlist amplifier.sp --osdi target/bsim4_ecl.osdi --probe 'v(out)'
```

The SG13G2 passive certification checks SHA-256 for the upstream resistor and
capacitor library files and their included models. It runs rppd and rhigh
with the r3_cmc OSDI library and cap_cmim with the SPICE capacitor model at
the typical, best and worst corners. Each geometry is checked against
ngspice-47 for DC and complex AC admittance and transient voltage.

The SG13G2 checks also exercise the SHA-256-pinned `sg13_hv_svaricap` wrapper and
`diodes.lib` directly. The wrapper's voltage-dependent well resistance uses
the scoped terminal voltage divided by the resistance expression. Both native
MOSVAR instances receive `dta=trise`. The diode model handles the well's
sidewall geometry and the Level-3 models in `dantenna` and `dpantenna`.

The SKY130 check selects TT, SS and FF from a corner index restricted to the two supplied SKY130 01v8 families. It checks 180 NFET and 108 PFET bins at two biases per corner (1,728 comparisons), a three-stage TT ring oscillator within 0.5% of ngspice-47, and TT NFET transient and mismatch results.

To check adjoining geometry bins, use a single-point SPICE deck whose top-level parameters `l` and `w` drive its normal model selection and instance geometry. This command elaborates it at 130 nm ± 1 pm, keeping width at 1 µm. It probes the selected instance at the same descriptor-node voltages on both sides. Unspecified bias nodes default to zero. Select intrinsic drain and gate rows for devices with access resistances.

```sh
zams check-bin --netlist mos.sp --instance m1 --axis l \
  --length 130n --width 1u --step 1p --drain di --gate g \
  --bias d=0.2,di=0.2,g=1 --charges d,g,s,b
```

A discontinuity beyond `--gm-atol` (siemens) or `--charge-atol` (coulombs) plus the `--rtol` allowance fails the check and identifies the quantity and boundary.

## DC and AC sensitivities

Add `.sens V(out)` to a deck for the DC operating point. Use `.sens V(out,ref) AC DEC 10 1 1meg` for a differential phasor, or `.sens I(Vin)` to read a branch current. For example, run the following command.

```sh
zams sens --netlist filter.sp --format csv
```

Each row gives a flattened element parameter, its nominal value, and the output derivative per unit change in that parameter. AC reports real and imaginary derivatives at each frequency and includes the change in nonlinear operating point. For instance, a capacitor row in an AC voltage table gives volts per farad. A `.step` sweep adds its coordinates to each row.

The table covers individual R, C and L values, E/F/G/H gains, K coupling coefficients, built-in diode saturation currents and thermal voltages, and switch on/off resistances at the settled switch state. Independent sources contribute their scalar DC value and, in AC analysis, the magnitude and phase of an explicit AC excitation. Phase derivatives are per degree. Element values are differentiated independently at the elaborated deck point.

For OSDI devices that expose real instance parameters `w` or `l`, rows such as `xamp.m1.w` give the output derivative per meter. The solver reruns instance setup on both sides of the nominal geometry at the same terminal and internal-node bias. If either perturbation changes which nodes collapse, the analysis reports the affected parameter.

## Extracted RC networks

```sh
zams rc --netlist chip.spef
zams sim --netlist driver.sp --parasitics chip.spef --probe 'v(out)'
```

The `rc` command reports the number of nodes, resistors and capacitors loaded. `--parasitics` connects extracted nodes and instance pins to the circuit. DSPF uses SPICE R/C values and its declared ground net. SPEF import expands the name map, scales resistance and capacitance units, reads grounded and coupling capacitors, and selects the typical value in a min:typ:max triplet.

Use `zams rc --netlist chip.spef --reduce reduced.dspf --fmax 1g --rtol 0.01` to reduce internal nodes. TICER keeps a pivot when elimination would produce a negative capacitance. It checks the worst row-relative admittance error at four frequencies and halves the elimination time-constant cutoff if a check exceeds tolerance. After 16 unsuccessful attempts it exports the original branches. DSPF output retains the declared positional port order. If the declared ground is a named subcircuit port, reduction preserves that return separately from global node `0`. Flat `--parasitics` imports ground the declared net.

Reduction keeps each terminal tied by an ideal SPEF short, including terminals supplied with `--ports`. The reduced DSPF uses zero-ohm `R__zams_short_` branches for these connections. On reload, `--parasitics` stamps each tie as a zero-volt source.

DSPF `*|GROUND_NET` applies to the whole extraction, including earlier pins and RC cards. Repeated declarations must name the same net, ignoring case.

### IEEE 1481 SPEF hierarchical pins

Set `*DIVIDER` between hierarchy components (default `/`) and
`*DELIMITER` before the terminal (default `:`). Each takes one character.
The [route extraction](route.spef) connects the top-level port `in` to
one nested pin in [route.sp](route.sp).

```text
*SPEF "IEEE 1481-1998"
*DIVIDER |
*DELIMITER :
*R_UNIT 1 KOHM
*NAME_MAP
*1 Xbank
*2 Xlane
*3 din
*D_NET in 0
*CONN
*P in I
*I *1|*2:*3 I
*RES
1 in *1|*2:*3 1
*END
```

Under `*CONN`, `*P` names a port and `*I` names an instance pin.
Zams expands each `*NAME_MAP` reference separately. Splitting
`Xbank|Xlane:din` at the last `:` gives the instance path `Xbank|Xlane`
and the terminal `din`. Following `|` through the subcircuit calls selects
`Xlane` inside `Xbank`. The extracted resistor goes in series with that
pin's 1 kΩ load. Other instances of the same cell keep their connections.

When a terminal contains the pin delimiter, escape the literal character
or map the terminal separately. With `*DELIMITER .`, both `Xlane.din\.v`
and `Xlane.*3` with `*3 din.v` select the terminal `din.v`.

```sh
zams rc --netlist route.spef
zams dc --netlist route.sp --probe 'i(vsrc)'
zams dc --netlist route.sp --parasitics route.spef --probe 'i(vsrc)'
```

Expect one extracted resistor. The source current changes from −1 mA
to −0.5 mA. For a hierarchical port or net such as `Xbank|tap`, use the
divider even when there are no `*I` entries.

With `*BUS_DELIMITER [ ]`, `*1|*2:*3[4]` selects `din[4]` on the same
instance path in a deck with that bus. Match the deck's bus spelling.
Escaped and plain brackets from `*BUS_DELIMITER` refer to the same bit.
For example, `din\[4\]` and `din[4]` match. An undefined map reference,
an empty pin name or a multicharacter hierarchy divider causes an error.

Reduction preserves expanded pin names and records the hierarchy divider in DSPF. It keeps private hierarchical nodes that connect to the deck without adding them to the subcircuit's public port list. The `*DEFINE`, `*POWER_NETS` and `*GROUND_NETS` sections are metadata. Declare electrical ports in `*PORTS` or `*CONN` and supply the subcircuit definitions in the deck.

In a SPEF `*D_NET` without resistor records, instance pins share the net's node. This also applies to capacitors that refer to those pins from other nets. A net with resistor records retains its individual pin connections.

## Binary format

With explicit `--wave-format xwf1`, the file starts with the eight ASCII bytes `XEZIMWF1`, followed by a little-endian u32 column count. Each column label consists of a u32 byte length followed by its UTF-8 bytes. Sweep coordinates, when present, precede `time_s`. Probe columns follow in command-line order.

Each group starts with a little-endian u32 row count. For each column in schema order, the group contains that many contiguous little-endian IEEE 754 binary64 values. A zero row count marks the end. The writer buffers up to 8 MiB of sample data for the 1,024-probe workload and publishes the file after the recording finishes.

### Compressed XWF2 recordings

`sim --wave-out FILE` writes XEZIMWF2 for any filename. Both `wave` and `zoom` can open it. The XWF2 writer preserves every binary64 bit, including signed zeros, infinities and NaN payloads in probe columns. Only the time column requires finite, nondecreasing values within each sweep point.

```sh
zams sim --netlist inverter.sp --probe 'v(in),v(out)' --wave-out run.xwf2
zams zoom --wave-in run.xwf2 --probe 'v(out)' --start 1e-9 --end 4e-9
```

The query prints a CSV row with the sample count and extrema for the inclusive time interval. Use `--run N` to select a zero-based sweep point. Empty and all-NaN intervals have blank extrema. The Rust API in `zams_cli::xwf2::Reader` also provides exact sample reads and extrema by half-open row range. A min/max query reads at most two partial blocks and logarithmically many on-disk tree nodes.

Use `wave` to extract samples, compare recordings, locate crossings, or write an ngspice rawfile.

```sh
zams wave slice run.xwf2 --probe 'v(in),v(out)' --start 1e-9 --end 4e-9
zams wave query run.xwf2 --probe 'v(out)' --run 0
zams wave diff reference.xwf2 run.xwf2 --probe 'v(out)' --atol 1e-6 --rtol 1e-4
zams wave find run.xwf2 --probe 'v(out)' --cross 0.9
zams wave export run.xwf2 --format raw --out run.raw
zams wave export run.xwf2 --format csv --run 1 --out second.csv
zams wave export run.xwf2 --format fst --run 1 --out second.fst
```

Time windows include both endpoints and all samples at a repeated timestamp. Slice, query and find default to run 0. Diff and CSV/RAW export process every run in recording order unless you select `--run N`. Diff requires equal run counts. CSV and RAW default to stdout. A probe selection on slice or CSV/RAW export includes time as the first column. A full CSV retains the recording's column order. Binary RAW stores time first and writes one transient plot per run using little-endian binary64 values.

`wave query` writes the same CSV as `wave slice` and requires at least one named probe and one selected sample. An empty window or unknown probe produces a diagnostic on stderr and a failing exit status before the CSV header is written.

Slice, CSV and sampled FST keep the first occurrence of each selected column, even if several probe spellings resolve to it. For a decimal endpoint on a whole femtosecond, an exact time match takes precedence in each run. If there is none, these commands also accept the time produced by multiplying a whole cosim tick count by its tick period when it rounds to the same femtosecond. CSV writes the original sample times.

Each RAW plot has the title `XWF2 run N`, where N is the original zero-based run number. `No. Points` counts the selected rows in that run, including repeated timestamps. An empty selection writes a zero-point header with no binary samples. Probe labels starting with `v(` or `i(` must be valid transient probes and export as `voltage` or `current`, respectively. Other probes use `notype`.

RAW names the time scale `time`. Sweep coordinates preceding the last `time_s` column in XWF2 become `sweep_<label>` vectors of type `notype`. For example, a `vdd` sweep exports as `sweep_vdd` so ngspice can still read the measured voltage as `v(vdd)`. If a generated name conflicts with a selected probe, its voltage alias or an earlier coordinate, the exporter adds `_2`, `_3` and so on, ignoring case. CSV keeps the original labels.

FST export requires a file destination and a `time_s` column. Select `--run N` for a multi-run file. Timestamps round to the nearest femtosecond with ties to even. GTKWave shows sampled `d(...)` columns as four-state wires and other probes as reals under `zams`. The exporter keeps the last sample of a flat segment before a slope so linear interpolation preserves the plateau.

VCD and FST encode whitespace, backslashes, percent signs and bytes outside printable ASCII as `%HH` using the UTF-8 bytes of the recorded name. For example, `v(a b)` appears as `v(a%20b)` and `v(a%20b)` appears as `v(a%2520b)`. Use the original label with `--probe`.

Diff compares each pair of samples on the same time grid. Its CSV gives the sample count, count outside tolerance, maximum absolute error, RMS error, and the first time of maximum error (blank for identical values). The tolerance is `atol + rtol * max(abs(a), abs(b))`. Both tolerances default to zero. Signed zeros compare equal. Nonfinite values match when their bits agree. A grid mismatch or any sample outside tolerance gives a failing exit status.

`wave diff` rejects a standalone `a` or `A` suffix on `--atol` and `--rtol`
because it could mean atto or ampere. For an absolute tolerance of one
attovolt on a voltage probe, write `--atol 1e-18`. For a current probe,
`--atol 1amp` and `--atol 1mA` mean one ampere and one milliampere.

Find emits the absolute right-hand row, interpolated crossing time, and direction. A rising edge arrives at or passes the level from below. A falling edge arrives from above. Both samples must be finite and inside the selected window. A plateau on the level counts once on arrival. The segment tree skips intervals wholly on one side of the threshold and checks transitions between blocks.

### Offline measurements, Fourier harmonics and SOA

```sh
zams sim --netlist inverter.sp --probe 'v(in),v(out)' --wave-grid accepted --wave-out run.xwf2
zams wave meas run.xwf2 --meas '.meas tran delay trig v(in) val=0.5 rise=1 targ v(out) val=0.5 fall=1'
zams wave four run.xwf2 --probe 'v(out)' --fundamental 1Meg --harmonics 5
zams wave fft uniform.xwf2 --probe 'v(out)' --sample-rate 1G
zams wave soa run.xwf2 --probe 'v(out,in)' --limit 1.8
```

Each query prints JSON from one run. Multi-run recordings require `--run N` to choose a sweep. Use `--start SEC --end SEC` to select an inclusive window of stored rows. Differential probes can use two recorded voltages. The reader decodes selected columns one block at a time. Use `--no-prune` to compare a full sequential scan of the window with the indexed result.

`wave meas` accepts transient measurement operations, SPICE numeric suffixes, and constant expressions. Supply numeric values for deck parameters. Its `measurements` object contains the named result. Replay uses the online accumulator and interpolates window boundaries and threshold crossings between adjacent recorded endpoints.

Bit-exact agreement requires the same endpoint trajectory and the same interpolation. Record the probe terminals with `sim --wave-grid accepted` to capture the initial bias and every accepted endpoint, including those before the print start time. An accepted-grid restart emits only endpoints after the checkpoint. Print-grid recordings measure the piecewise-linear trajectory on their own grid.

For power `INTEG` and `AVG`, online measurements use quadratic dense output for voltage and current. XWF2 omits internal solver stages even on the accepted grid. Replay linearly interpolates each terminal and integrates their product, so the results can differ. For example, with a 0 to 1 V ramp over 1 µs, a load drawing `1m*v(in)^2`, and `.tran 50n 1u 0 500n`, online `integ p(in,v1)` gives the analytic 250 pJ while accepted-grid replay gives about 265.8 pJ. Exact dense replay would require a separately versioned extension to store stage data.

`wave four` integrates the linear segments over the final fundamental period ending at the last selected sample. Its JSON contains signed DC, peak harmonic amplitudes, cosine-reference phases in degrees, and THD in percent. A complete period and a numerically resolved fundamental are required. Each contributing sample interval must be shorter than half a period of the highest requested harmonic.

`wave fft` treats the selected rows as uniformly spaced at the supplied positive sample rate in Hz. Timestamps select the window. The command does no resampling. Select a power of two between 2 and 2²⁴ samples. A flat trace or a nonfinite sample produces a diagnostic. The JSON `bins` array runs from signed DC through Nyquist with peak amplitudes and cosine-reference phases in degrees.

`wave soa` returns the earliest sample attaining the greatest absolute value, its signed value and time, the limit, and a strict above-limit verdict. Its `"sampled_grid": true` field identifies the scope of the verdict. An empty window or any non-finite sample in the selected probe and window yields an error.

### NRZ eye measurements

```sh
zams wave eye run.xwf2 --probe 'v(out)' --ui 100p --threshold 0.9
zams wave eye run.xwf2 --probe 'v(p),v(n)' --ui 100p --phase 5p
zams wave eye run.xwf2 --probe 'v(out)' --ui 100p --cdr pll --cdr-bw 20meg --target-ber 1e-12
```

`--phase` sets the time of an ideal bit edge and defaults to zero seconds. For a pair of columns, the reader subtracts the negative terminal at each recorded timestamp before interpolating. The default threshold is zero volts for a pair and the midpoint of the observed finite extrema for a single column.

The JSON report gives `eye_width` in seconds for the threshold-free interval containing the UI center. A dwell at threshold occupies its entire interval. At the UI center, `eye_height` is the lowest upper-rail voltage minus the highest lower-rail voltage, in volts. Both measurements use linear interpolation between adjacent finite samples. Each threshold arrival contributes one timing error relative to the nearest ideal edge. `jitter_pp` is the range of those errors and `jitter_rms` is their root mean square about the supplied clock, both in seconds.

By default the report combines all runs. Each run and each gap in finite samples breaks the trace. Use `--run N` to select one run or `--no-prune` to scan every selected block. A closed eye, missing crossings, or missing center rails produces a diagnostic and a failing exit status.

With `--cdr pll`, the first crossing anchors a type-II clock recovery loop. `--ui` gives the nominal period. The default `--cdr-bw` is 0.01/UI in Hz (the continuous-time closed-loop −3 dB bandwidth), and `--cdr-damping` defaults to 1/√2. During the first `--cdr-lock-ui` bit intervals (default 128), a straight-line fit to the crossing times estimates the starting phase and period. Set the interval to zero to start tracking at the nominal period immediately.

Between transitions the clock advances by an integer number of recovered UIs. An ambiguous count under ±1000 ppm holdover uncertainty, a repeated bit edge, or a phase wrap relative to the midpoint of the locked phase errors starts a new acquisition. Runs and nonfinite samples also start a fresh track. Only confirmed locked intervals contribute to recovered eye measurements. The report includes the mean recovered period `ui_hat` in seconds, `locked_transitions`, `lock_segments`, and `lock_losses`. Each locked transition contributes its TIE **before** phase and frequency correction.

`--target-ber` fits the TIE samples from the selected clock to two equally weighted Gaussian components with a common standard deviation. The report gives their separation `dj_pp` and standard deviation `rj_rms` in seconds. Exact two-point samples bypass the fit and retain their measured separation with zero random jitter, regardless of how often each value occurs.

For other samples, the fitter uses expectation maximization (EM). If the excess kurtosis of `N` samples is below `−sqrt(24/N)`, it initializes the two means and shared variance from the second and fourth moments. Otherwise it splits the samples at their mean and initializes EM with the two group means and pooled within-group variance. In this second case, a split with positive variance must improve the log likelihood over a single Gaussian by more than `ln(N)/2`, the Bayesian information criterion (BIC) penalty for one additional mean. Otherwise the fit reports zero `dj_pp` and assigns the full standard deviation to `rj_rms`.

Near-zero excess kurtosis alone cannot establish unimodality. For example, 80 edges near −100 ps and 20 near +100 ps, each group evenly jittered by ±5 ps, give excess kurtosis 0.248. The fit resolves 200 ps of deterministic jitter and 5 ps of random jitter. At 1 ns UI with a transition every bit, the opening at BER `1e-12` is about 730.63 ps.

On a fixed clock, the fit uses the first crossing at each bit edge. The `repeat_crossings` field counts later crossings at the same edge, which still contribute to the raw eye measurements. The report estimates transition density `rho_t` from the number of complete inter-edge intervals divided by their total bit count. With F the fitted CDF, the solver finds the two crossings of `rho_t * (1 − F(x) + F(x − ui_hat)) = target_ber`. Their separation is `eye_width_at_ber`, and `tj_at_ber` is the remaining part of one UI, both in seconds. Zero random jitter uses the limiting step boundaries. Recovery and BER analysis require at least 64 qualifying transitions. A target below the modeled BER floor produces a closed-eye diagnostic. A target at or above the transition BER gives a full UI of opening.

### XWF2 file layout

All XWF2 multibyte fields are little-endian. The file has these sections in order.

1. The header holds `XEZIMWF2`, the u32 column count, the u32 group capacity, and the length-prefixed column labels used in XWF1.
2. Each group has one independent block per column. All groups except the last contain exactly the group capacity. The first block byte selects raw binary64 (0), one repeated binary64 (1), XOR deltas (2), or decimal integer deltas (3). The decimal mode stores a one-byte exponent before the LZ4 block. Reconstruction divides the signed integer by 10 to that exponent. The writer checks the reconstructed bits before selecting this encoding. Both delta modes start at zero, transpose the eight little-endian delta bytes into contiguous byte planes, and use independent raw LZ4 blocks.
3. Each column has a segment tree of `2 * groups - 1` fixed-width entries, numbered from one. Leaves start at `groups` and follow recording order. Each entry holds a u64 payload offset, a u32 byte count, and two binary64 extrema. Internal entries have zero offset. A byte count of one on an internal root certifies that the entire column is finite. Other internal byte counts are zero. NaNs are skipped and an empty bound uses positive infinity for the minimum and negative infinity for the maximum.
4. The run directory holds one u64 first-row index per run. A u64 metadata checksum follows it. The footer holds the u64 tree offset, total row count, run count, and the eight bytes `XWF2MET!`. On open, the reader verifies the FNV-1a of the header (including labels), run directory, and three numeric footer fields in that order. Each encoded block and each tree entry carries a trailing little-endian u64 FNV-1a of its preceding payload, verified on access. The reader also accepts the previous block-checksummed layout marked `XWF2FNV!` and the original checksum-free layout marked `XWF2END!`.

### Analog disk restart

```sh
zams sim --netlist inverter.sp --probe 'v(out)' --save-state run.ckp --save-at 2e-9
zams sim --netlist inverter.sp --probe 'v(out)' --restart run.ckp --wave-out suffix.xwf2
```

The first command writes the checkpoint at the first accepted solver endpoint at or after the requested time, reports the actual time on stderr, and continues to tstop. Omitting `--save-at` saves at tstop. Restart emits the remaining print samples on the deck's original time grid. Full-run transient measurements resume with their accumulated values. Each checkpoint applies to one analog run.

The checksummed `XAMSCKP2` image binds the circuit topology, device parameters and integrator configuration. It includes charge and flux history, adaptive step control, switch states, passive delay lines, and native TRAL linearizations. Native models must support a portable checkpoint. Models with arena-private state and callbacks without a portable identity report an error. Mixed-signal scheduler state requires the mixed-signal replay workflow.

The workspace test suite includes the million-row, 1,024-probe scale test. Its waveform contains a time ramp, a repeating decimal sawtooth and 1,023 DC probes. To print the compressed size and elapsed zoom time for an optimized build, run the following command.

```sh
cargo test --offline --release -p zams-cli --test xwf2 full_scale_xwf2 -- --nocapture
```
