# Spectre and HSPICE decks

## Running several analyses

Run `zams tb.scs --threads 4 --json` to execute analyses in declaration order.
The worker count defaults to 1. Set `--threads` to a number from 1 through 256
or use `--threads auto` for up to 8 CPUs. A circuit without an analysis or
control program gets an operating point and a warning.
Use `-o results.json` to keep the result tables, including embedded stability,
transfer and periodic analyses. For example, the following deck computes a
carrier and two readouts.

```text
simulator lang=spectre
drive (in 0) vsource type=sine dc=1 ampl=0.1 freq=1M mag=1
R1 (in out) resistor r=1k
R2 (out 0) resistor r=2k
save out
carrier pss fund=1M harms=3
pn (out 0) pnoise start=1k stop=2k lin=2
px (out 0) hbxf start=1k stop=2k lin=2
```

Driven single-tone `pss` uses harmonic balance and requires explicit
`harms` from 1 through 31. The result reports `"method":"hb"`.
The carrier and transfer analysis can share an orbit. Periodic noise
uses its own readout circuit. The report counts solves in `orbit_solves`.

Spectre `save *` selects node voltages. Use `save drive:p` or `save drive:1`
for current into the first terminal of a voltage or current source.
The same selectors work for resistors, capacitors, inductors, diodes and
top-level subcircuit instances. For example, `save load:1` on a resistor
selects `@load[i]`. In DC and transient runs, Zams samples the source
or device directly. Capacitor current uses the accepted charge history.
For a cell, Zams sums the currents into child terminals connected to the
first port and reports an error if a required current is unavailable.
These saves leave the circuit topology unchanged.
Both `options save=all` and `options save=allpub`
include the default node voltages and source currents. Use `currents=none`
with either mode to omit implicit currents. Other options include
`save=selected`, `currents=all` and geometry `scale`. Positive, finite `pivrel` and
`rforce` produce warnings. Behavioral sources accept `bsource v=` or
`i=` expressions with voltage and current probes. For example,
`b1 (out 0) bsource v=max(v(in), 1)` follows the input voltage above
1 V and holds the output at 1 V below that threshold.
A four-terminal `relay` varies conductance smoothly
between `vt1` and `vt2`. For binary stimuli use, for example,
`type=prbs period=1n order=7 seed=1 nbits=127` on a source. The pattern
repeats every `nbits` bits through the end of the transient. By default,
the pattern spans one full sequence of 2ⁿ − 1 bits for order n.

In a `simulator lang=spice` section, `.save`, `.print` and `.probe` select
signals in deck order alongside Spectre `save` statements. A direct run
executes the section's `.control` program. Use `run` to execute the deck's
declared analyses or issue commands such as `tran 1n 2n` inside the block.

You can use instance parameters in expressions for relay thresholds,
switch resistances, PRBS timing and signal levels. With `parameters tb=1n hi=1.2`, use
`type=prbs period=tb val1=hi rise=tb/100 fall=tb/100`.
Use `m=2` for two parallel copies of a `vccs`, `cccs`, current-output
`bsource`, `relay`, `svccs`, `tline` or `mtline`.

## HSPICE sweeps and checks

* Set `.option parhier=global` to give the outermost binding precedence,
  including a parameter defined in an intermediate instance. Use
  `parhier=local` for the subcircuit binding. Omitting the option keeps
  the local binding and warns on collisions. Each sweep point and
  `.alter` case uses the options in its active branches and includes.
* Append `sweep monte=3` to draw three trials per point. For example,
  `.dc data=tab sweep monte=3` visits each alter case, then each table row,
  then trials 0 through 2.
* Use `V1 x 0 PAT (1 0 0 1p 1p 1n b010)` or `.vec 'input.vec'` for
  binary inputs. Vector files require `radix 1`, `io i` and a `vname` per
  column. Comparison columns are unsupported.
* Use `.lstb V1 lin 2 1k 2k` for a single loop or supply two voltage
  sources for a differential loop. MOS output aliases include LX1–4,
  LX7–8 and LV9–10. Unknown indices fail validation.
* Both `.assert v(out) max=1.2` and `.biaschk v(out) max=1.2` require
  a transient analysis. A violation or unresolved check fails the run.
  MC and PVT campaigns check the sampled circuit before starting a DC
  sweep. `cosim` rejects these cards because coupled waveform limits are
  unsupported.

For a scalar measurement goal, use a bracketed search. Zams solves both
endpoints and then bisects the interval, publishing only a converged trial.

```text
* Find the input for a target voltage
.param x=opt1(1,0,2)
.model search opt method=bisection relin=1e-4 relout=1e-4 itropt=30
V1 x 0 {x}
R1 x 0 1k
.tran 1n 3n sweep optimize=opt1 results=y model=search
.meas tran y find v(x) at=2n goal=0.8
.end
```
