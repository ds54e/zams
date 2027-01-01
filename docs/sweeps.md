# Sweeps, batch runs and measurements

Run the [divider](../crates/zams-cli/examples/divider.sp) from
`crates/zams-cli/examples` with `zams dc --netlist divider.sp --probe 'v(out)'`
to see the repeated 2 V input. Use `zams sim --netlist divider.sp --json`
to read the transient measurements. For deck syntax, see the
[SPICE and Spectre input grammar](netlists.md#input-grammar).

## Element and temperature sweeps

`.step R1 1k 3k 1k` runs the analysis at 1, 2 and 3 kΩ. A bare name selects a top-level independent source or scalar R/C/L instance before a parameter of the same name. Unknown targets stop the run.

If a passive depends on a parameter of the same name, the bare step sweeps the parameter. For example, with `.param cl=1p ceff={cl/2}` and `CL out 0 {ceff}`, `.step CL list 6p` gives 3 pF. If only other expressions use the parameter, a SPICE deck stops with an ambiguity error. In a mixed Spectre deck the device step keeps that parameter independent. Use `.step param CL list 6p` to select the parameter explicitly.

Each column in a SPICE `.data` sweep must name a top-level parameter or a free parameter in an expression. A declaration local to a `.subckt` does not qualify.

Direct element steps and scalar `alter` commands reject capacitors with `Q=` and inductors with `flux=`. To vary a coefficient while preserving the law, use `.param cc=1n`, `C1 y 0 Q='{cc}*x'` and `.step param cc list 1n 4n`.

Transient analyses reject direct steps like `.step V1` or `.step I1` on `PULSE`, `SIN`, `PWL` (including `PWL FILE=`), `EXP`, `SFFM` and `AM` sources. To sweep an amplitude, use `.param amp=1`, `V1 in 0 PULSE(0 {amp} 0 1n 1n 5n 10n)` and `.step param amp list 1 3`. In DC analyses a direct source step sets the bias.

`.dc R1 1k 3k 1k` sweeps nominal resistance and `.dc temp 27 127 50` sweeps temperature in °C. Zams rebuilds each point to apply temperature coefficients and continues from the previous solution and settled switch states in sweep order. Each outer step or Monte Carlo trial starts a fresh curve. For `mismatch dc`, the nominal circuit and the statistical perturbations use the same point temperature, including expressions that read `temper`. Measurements use the full curve, so `.meas dc mid find v(out) at=77` reads the 77 °C point.

A scalar `--temp 125` replaces a `.dc temp` range with one temperature and preserves any other DC axis. A temperature list conflicts with a DC temperature sweep.

For a SPICE analysis with `data=NAME`, a scalar `--set rr=2k` replaces the `rr` column in every selected row. Likewise, `--temp 125` replaces the `temp` column. The row order and other columns stay unchanged. A list such as `--set rr=2k,5k` or `--temp 125,150` conflicts with the corresponding table axis.

### Spectre sweeps

Spectre `d1 dc param=vin start=0 stop=2 step=1` also produces one DC curve per corner. Zams reevaluates dependent expressions at each value and carries the settled bias and switch state across compatible points. Both direct runs and `zams dc` measure the entire curve. The RAW scale is `param-sweep` for a design parameter and `temp-sweep` for `param=temp`.

Spectre waveform sources use `dc` for DC and AC bias. For `type=sine`, `sinedc` sets the transient and harmonic-balance offset, defaulting to `dc`. Direct execution sweeps only analyses inside the `sweep` braces. Others retain nominal values. Interleaved `alter` cards affect subsequent analyses.

For Spectre `type=pulse` and `type=prbs`, specifying only `rise` or `fall` sets both transition times. If both are omitted, a periodic pulse uses 1% of its period and PRBS uses 10% of its bit duration.

Zams translates `type=pulse` to SPICE `PULSE`. Each zero transition time uses the transient print interval (`TSTEP`), including both edges of a one-shot pulse with no transition times specified. Set positive times to keep pulse edges independent of the print interval. For `type=prbs`, zero transition times give ideal steps.

For a Spectre independent source, `sweep dev=drive param=dc values=[1 0.5 0 0.5]` around a DC operating point follows the list in order. Both direct execution and `zams dc` continue from the preceding solution, so a hysteretic switch can have different states on the two visits to 0.5 V.

In a mixed Spectre deck, a SPICE `.four` card uses the preceding transient and its sweep, or the first transient if the card comes first. Run `dcmatch`, `acmatch` and `hbmatch` separately with `zams mismatch dc`, `zams mismatch ac` and `zams mismatch hb` respectively. Direct execution and `zams compat` report these cards as unsupported in batch mode.

### Alternate cases

Restating `.tran`, `.dc` or `.ac` replaces that analysis for the case. An alternate `.ic` or `.nodeset` overrides only the specified nodes of the same directive. Each `.alter` case keeps the base `.assert`, `.biaschk` and `.soa` limits and adds any new limits, including bounds on the same probe.

Spectre expressions can read `temp` and `tnom` in degrees Celsius. Both default to 27. An operating temperature sweep or alter updates `temp`.

## Control blocks and batch output

For `zams -b circuit.sp`, put solver options first. Issue analyses inside `.control` or use `run` with deck analyses. Both forms share the [control plot and sample limits](limits.md#control-plots-and-samples). This example assumes `.tran` and node `out`.

```spice
.save v(out)
.control
  set wr_singlescale
  set numdgt=17
  run
  meas tran peak MAX v(out)
  write transient.raw v(out)
  wrdata samples.dat v(out)
.endc
```

`set nfreqs=30` requests DC and harmonics 1 through 29 for `fourier`. The count includes DC and must be an integer from 2 through 1025. `unset nfreqs` restores the default of 10. A bare `write` uses the current `rawfile` setting, for example `set rawfile=ripple.raw`. The default after `unset rawfile` is `rawspice.raw`. An explicit `write FILE` takes precedence.

The `fourier` command uses the last complete period of the selected transient. After `tran`, you can select probes with literal `set` or `foreach` values. If `meas tran` returns a period in `per`, use `let f0 = 1/per` followed by `fourier $&f0 v(out)` to analyze each plot at its measured frequency. Later edits, temperature changes and `reset` leave the waveform intact. The transient stays current for subsequent commands.

Across `.step` and `.alter`, `meas` measures each run and `let p=v(out)*2` computes a separate vector for each plot. `print p` and `echo "result = $&p"` report each plot in run order, including when redirected with `>` or `>>`. A literal message or a list of explicitly named vectors such as `print op1.p op2.p` prints once. `write` saves every RAW plot and `wrdata` concatenates text rows in run order. Use `setplot` to select one plot. A nested `dc` keeps all curves in one plot, including resistor and temperature sweeps. The vector `outer_value` gives the outer coordinate of each sample.

`foreach` assigns a global script variable on each pass. After `end`, the last assignment remains available, even if the variable already existed before the loop. A nested loop using the same name updates the same variable.

A sweep shares one control flow and one set of circuit edits. After an analysis, `if`, `while` and `dowhile` evaluate the condition on every active plot. If the truth values differ, the script stops before taking a branch or continuing a loop. The same check applies to `foreach` lists and to the targets and values of `alter`, `alterparam` and `altermod`. Use `setplot op1` to decide from one plot, or run the points separately for independent decisions.

Substitutions in `set` and writes to shared `const` variables must also agree across plots. For example, `let count=count+1` increments a shared counter once. If any plot has its own vector or measurement named `count`, an unqualified `let count=...` writes a local value on every plot and leaves `const.count` unchanged.

With AC active after a transient, `meas tran t1 when v(out)=$&thr` reads
`thr` from the AC plot at each sweep point and finds the crossing on the
matching transient. Both plots receive `t1`, so a subsequent
`meas tran t2 find v(in) at=$&t1` uses that point's crossing time.
After `setplot ac2`, only the matching transient is measured. In a sweep,
destroying an AC plot makes substitutions at that point use the transient
plot. Points outside the AC sweep are skipped. A failed substitution in
`meas`, `write` or `wrdata` gives input error 3.

If `let t1 = 0` initializes `const.t1` before a transient, `meas tran t1`
creates a separate value on each measured plot. On those plots,
`let t1 = t1*1e6` updates each local value. A new AC plot created afterward
still reads the initial zero until it gets its own `t1`.

In direct and batch runs, a `.control` block inside an `.alter` case runs only for that case. Cases without a local block inherit the base script or the deck analyses. Use `run` in a local block to execute the deck analyses with that case's changes.

After `op`, `echo "out = $&v(out) V" "current = $&i(v1) A"` substitutes the two probe values and removes each pair of quotes. Device edits take effect in command order. For example, `alter @v1[dc] = 3` followed by `alter v1 = 5` sets the bias to 5 V. Use `alter r.x1.r1 = 3k` to change only R1 in X1. The `l` in `alter @m1[l] = 2u` sets channel length. It also selects length on modeled resistors and capacitors, and inductance on inductors. `reset` discards device edits and applies pending `alterparam` values.

`write FILE`, `write FILE all`, `wrdata FILE all` and `print all` include the plot's saved signals and its `let` vectors. A native `meas tran` probe such as `v(out)` uses accepted time steps even when a `let` supplies the threshold or window after the analysis. Device probes, branch aliases, quoted probes, literal `set` and `foreach` choices and inline expressions such as `v(in)-v(out)` also use accepted steps. Inline expressions start at `tstart` and can use scalar variables such as `k` in `v(in)*k`. Measurements on multi-sample `let` vectors use their plot samples.

`reset` restores device values and solver options from the deck, including temperature, and applies pending `alterparam` changes. Existing plots remain available.

For multiple `dc` or multiple `ac` commands in `.control`, run `zams circuit.sp` or `zams -b circuit.sp` to measure each plot in order. The `dc`, `ac` and corresponding `mc --analysis` commands accept one control sweep of the selected kind. A second sweep gives input error 3.

In `.control` expressions, `im(x)` and `imag(x)` both return the imaginary part of `x`. Use `mag(i(vin))` for the magnitude of the current through source `Vin`.

In `.control`, `log(x)` and `ln(x)` use the natural logarithm. Use `log10(x)` for base 10.
Trigonometric functions use radians by default. Phase readouts such as `vp(out)`
default to degrees in direct runs and radians with `-b`. Use `set units=degrees`
or `set units=radians` to select the same units for both.

Use `write gain.raw vdb(out) vp(out)` after an AC sweep or
`write diff.raw v(a)-v(b)` after a transient. The RAW columns retain the
expression names.

Use separate directories for independent runs. Batch `-r FILE.raw` overrides deck writes. Batch defaults to the deck stem plus `.raw`. Use `.save all` or explicit signals, and `.option savecurrents` for branch currents. Without `--probe`, `sim` uses `.print`, `.save` and `.probe` in deck order. Move loops, conditionals, `let` and `alterparam` to a host script.

A constant signal in a `.four` measurement produces an undefined THD error. Full HB and PSS spectra retain a constant signal's DC value and zero harmonics, with an empty THD field (`null` in JSON). For a varying signal with an unresolved fundamental, deck `.four` retains the other harmonics and reports THD as `NaN` in text and `null` in JSON.

## DC list sweeps

For a nested DC sweep, `.meas dc` cards and `meas dc` commands measure each
outer bias independently. The `deriv()` vector function likewise uses only
samples from the same curve, including at the endpoints. Each curve needs
at least two samples. For example, `meas dc area integ v(x)` with outer
source `V2` at 0 and 10 V reports `area@v2=0` and `area@v2=10`. When both
measurements succeed, `area[0]` and `area[1]` hold the results in sweep order.

`.dc Vin LIST 0 2 2 1 0` retains both visits to 2 V and the reversal. Commas are optional, including after `LIST`, as in `.dc Iload LIST, 0, 1m, -1m`. A linear sweep uses `.dc Vin 0 2 0.1`. Nested axes report the outer coordinate before the inner one. `.step param rload list 1k 2k` repeats the analysis with each load. Declare the parameter or reference it in an expression. `.temp -40 27 125` adds temperature points. Each `.alter` starts from the original case (`alter=0`). Keep the combined [grid under the allocation limit](limits.md#pre-allocation-point-limits).

## FIND, WHEN and DERIV measurements

| Card | Result |
| --- | --- |
| `.meas tran sample FIND V(out) WHEN V(in)=1 RISE=1` | Output at first rising 1 V input |
| `.meas tran last_edge WHEN V(out)=250m CROSS=LAST` | Last crossing time in seconds |
| `.meas tran slew DERIV V(out) AT=3n` | Slope from bracketing accepted samples, V/s |
| `.meas dc first FIND V(out) AT=1` | Output at source value 1 |
| `.meas tran load FIND @r1[i] AT=5n` | Current through R1 at 5 ns |
| `.meas dc gain FIND @m1[gm] AT=1` | MOS transconductance at source value 1 |

Use `.meas tran gain AVG PAR('v(out)/v(in)') FROM=1u TO=5u` to average a voltage ratio after startup. DC and transient measurements evaluate `PAR` on solved samples. A zero denominator leaves the measurement unresolved only when it needs that sample, including for interpolation at a window boundary. Other measurements still run.

In AC measurements, `PAR` arithmetic uses the solved complex phasors and reports the real part of the result. For example, `v(b)/v(a)` divides phasors, while `vm(b)/vm(a)` divides magnitudes. Use `vp` for phase in degrees or `vdb` for decibels. Signed live `pwr` retains its small-signal response at the operating point.

Quote expressions with spaces or comparisons, as in `FIND PAR('v(a) >= 0.5 ? 1 : 0') AT=5n`. You can also use `PAR` on either side of a crossing condition, as in `WHEN PAR('2 * v(a)')=0.5`.

Direct runs, `sim`, `dc` and `ac` accept device observables in `.meas` without a `.save` card. Where no branch current exists, `i(r1)` selects `@r1[i]` and `i(m1)` selects `@m1[id]`. Use `check` without `--incremental` for these device measurements. `compat` validates them against the circuit.

In transient and DC measurements, `WHEN V(a)=V(b) RISE=1` finds the first rising zero crossing of `V(a)-V(b)`. The condition also works with `FIND` and `DERIV`. The two sides can use up to two distinct probes in total, including expressions such as `'2*V(b)'`. The output can use a separate probe, as in `.meas dc load FIND I(Vs) WHEN V(a)=V(b)`. Direct measurements and `wave meas` subtract before interpolating.

Use `RISE`, `FALL` or `CROSS` to disambiguate repeated crossings. Direct `--json` reports per-run measurements in `runs`. Check exit status and diagnostics for nulls. For a version 1 transient report use `sim --json -`.

DC and transient measurements count an arrival at a plateau once. To absorb solver roundoff, nonzero samples within four floating-point steps of a nonzero threshold count as equal to it. A zero threshold retains exact comparisons.

## Initial conditions

`.tran TPRINT TSTOP [TSTART [TMAX]]` defaults to DC startup with optional clamps like `.ic V(out)=0`. Trailing `UIC`, `sim --uic` or Spectre `skipdc=yes` uses `.ic` and capacitor/inductor `ic=` values, defaulting to zero. Parallel inductors preserve their initial flux difference under UIC. DC sets it to zero. See [OSDI startup limits](limits.md#transient-startup-and-thermal-limits) and the [ring startup pulse](limits.md#transient-ic-and-uic-on-foundry-osdi-mos-circuits).

An inductor's `ic=` sets the current in each parallel copy. For example, `L1 out 0 1m ic=0.2m m=2` starts with 0.4 mA total and has an equivalent inductance of 0.5 mH. Parallel capacitors share the same initial voltage.

Spectre `tran` integrates from time zero. Omit `start` or specify a literal zero. Use `outputstart=1u` to suppress output before 1 µs while retaining the circuit history from zero. SPICE `.tran` uses `TSTART` for the same output delay.

## Transient verification with ngspice

With `TSTART` zero, `zams sim --probe` starts at the first positive print time. Recordings such as `zams deck.scs -o trace.csv` also include the initial state at zero. Both include the stop time. For fresh UIC runs, compare from the first positive print time because ngspice omits time zero.

With ngspice available, run `zams sim --netlist divider.sp --probe 'v(out)' --verify-ngspice` from the example directory. Keep source, units and time grid fixed. For saved reference CSVs use the [check manifest](checks.md#check-manifest-v2).

Verification marks `EXP` delays and requests reference samples at print times for `EXP` sources and transmission lines (`T` and `O`). It preserves the grouping written in behavioral sources. ngspice 47 gives relational operators higher precedence than equality, so parenthesize mixed comparisons such as `(v(cmd)==v(sense))>0.5` for portable results.

## Spectre Monte Carlo

The [statistical divider](../crates/zams-cli/examples/divider.scs) gives both legs a shared process parameter and correlated local mismatch. `--variation process` keeps the ideal ratio fixed. See [seeded variation](analyses.md#variation-and-yield).

When a parent passes a varied resistor value to a child parameter with no variation law, `ohms=r` and `ohms=1*r` both pass the parent's sample. If the child binds the same varied parameter with `r=r`, it shares the process value and draws its own local mismatch.
