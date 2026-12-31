# SPICE and Spectre netlists

## Do this first

Without a checkout, use the [standalone RC example](#standalone-rc-example). Otherwise find the [divider](../crates/zams-cli/examples/divider.sp)'s last 250 mV crossing at 3.5 ns.

```sh
cd crates/zams-cli/examples
zams dc --netlist divider.sp --probe 'v(out)'
zams sim --netlist divider.sp --probe 'v(out)' --wave-out divider.zwf --json-out stats.json
zams wave find divider.zwf --probe 'v(out)' --cross 0.25
```

## Standalone RC example

The capacitor has a 1 µs time constant. Expect about 0.63 V after 1 µs
and a rising 0.5 V crossing near 0.70 µs.

```sh
cat > rc.sp <<'SPICE'
RC low-pass filter
Vin in 0 PULSE(0 1 0 10n 10n 5u 10u)
R1 in out 1k
C1 out 0 1n
.tran 100n 5u
.print tran v(out)
.end
SPICE
zams sim --netlist rc.sp --wave-out out.zwf
zams wave query out.zwf --probe 'v(out)' --start 1u --end 1u
zams wave find out.zwf --probe 'v(out)' --cross 0.5
```

## NumPy output

Use `zams deck.sp -o out.npy` or `zams wave export out.zwf --format npy --out out.npy`.
Read a trace with `numpy.load("out.npy", allow_pickle=False)["v(out)"]`.
Files use packed little-endian NumPy v1 records. Sweep coordinates and axes
come first. AC signals are complex doubles, other fields are real doubles.
Noise is power spectral density. Wave exports preserve stored real fields.
Separate analyses with different schemas into different files.

## Junction FETs

Use `J1 d g s channel area=2 m=3` with
`.model channel NJF(level=1 vto=-2 beta=1m lambda=0.01 cgs=5p cgd=3p)`.
NJF and PJF support operating point, DC, AC, transient and small-signal
noise. Area scales device geometry and M counts parallel devices. Supply
`temp` in Celsius or `dtemp` as an offset. With `UIC`, instance `ic=vds,vgs`
initializes the intrinsic gate-drain and gate-source charges at `vgs-vds`
and `vgs`, respectively. The source may float. Instance `ic=` leaves the
DC operating point unchanged. Sensitivity and level 2 are unsupported.

## Input grammar

Start a SPICE file with a title. The first line is title text even when it begins with a dot. An explicit `.title`, `.include`, `.inc`, `.lib` or simulator language header can occupy that line. Protection markers are rejected even on the first line. Included files start directly with cards.

If an existing root deck starts with `.param`, `.options`, `.ic` or `.temp`, insert a title above it so the card takes effect.

Use `0` for ground, `*` for a comment line, `+` for continuation and `.end` to finish. Write element name, ordered nodes, then value or model and parameters. Commas may separate pins, as in `R1 out,0 1k m=2`. A source current is positive from its first node to its second. Use `X` for a subcircuit instance and keep its terminal order identical to `.subckt`.

```spice
Parameterized divider
.param rload=1k
Vin in 0 PWL(0 0 2n 2 4n 0)
Rupper in out 1k
Rlower out 0 {rload}
.tran 100p 4n
.save v(out)
.meas tran last_edge WHEN v(out)=250m CROSS=LAST
.end
```

Use `.include "models.sp"` for a file or `.lib "models.lib" tt` for a section. Nested paths resolve relative to their containing file. When you open a root deck or a `study run` manifest through a symbolic link, relative paths in that file start in the link's directory. Match model family and geometry units before [loading a PDK](pdk.md). Native `pre_osdi` directives load executable code.

Zams ignores local `.spiceinit` files in the working and deck directories.
Use `--spiceinit PATH` to select a trusted startup file explicitly. Otherwise
Zams checks `$HOME/.spiceinit` and then the active `$PDK` kit under an absolute
`$PDK_ROOT`. A relative root or an absolute kit path without a root skips
kit startup with a note. Relative `osdi` paths start in the startup file's own directory.
After resolving symlinks, each library must be named by `--osdi`, be inside
the explicit startup directory or the active kit, or match a verified
installed engine. Neither `$PDK_ROOT` alone nor a `sourcepath` entry grants trust.

Zams reports the canonical path and SHA-256 on stderr before loading a
private copy. Linux seals the copy in memory. Only use trusted models and
dependencies that can be found independently of the original model directory.

Specify each parameter once per SPICE `.model` or Spectre `model` declaration.
Names are case-insensitive across continuation lines. For example, `version`
and `VERSION` on the same card conflict even if one value is quoted.

Direct and `-b` runs schedule analyses in the selected SPICE branch, including analyses from files it includes. The space before a condition is optional in `.if(corner==1)` and `.elseif(corner==2)`.

Spectre starts with `simulator lang=spectre`. Put nodes in parentheses, use named device types and arguments, and give analyses instance names. For example, save as `bias.scs` and run `zams dc --netlist bias.scs --probe 'v(out)'` for 0.5 V.

```text
simulator lang=spectre
parameters r=1k
bias (top 0) vsource dc=1
upper (top out) resistor r=r
lower (out 0) resistor r=r
```

Spectre net, port and instance names accept `\<`, `\>`, `\[`, `\]`, `\+`, `\-` and `\.`. Use the same spelling in `save`. For example, `save data\<0\>` writes `v(data<0>)`. In a save path, `.` separates hierarchy levels and `\.` selects a literal dot (encoded as `%2e` in the output).

Append `d1 dc dev=bias values=[0 1 0.5]` to visit those source voltages in order. The divider produces 0, 0.5 and 0.25 V at `out`. Repeated values and reversals keep the previous operating point for DC continuation.

After `simulator lang=spice`, use `.lib "models.lib" tt` to select a SPICE library section. The [element and temperature sweeps](sweeps.md#element-and-temperature-sweeps) also work in that section of a mixed deck. In SPICE parameter and resistor expressions, `temper` reads the operating temperature in °C. Monte Carlo runs draw fresh `agauss` and `gauss` values for each trial.

Spectre source parameters `mag` and `pacmag` default to zero. A phase alone supplies no excitation. In Spectre expressions, `2**3**2` evaluates to 512, `-2**2` to 4 and `2==1<1` to 0. SPICE keeps left-associative powers.

See [Spectre and HSPICE examples](../crates/zams-cli/examples/commercial.md).

### Deck compatibility

`zams compat DECK [--json]` checks declared analyses across includes, subcircuits and sweeps. Use trusted decks. Validation may load OSDI libraries and skips convergence checks.

```sh
zams compat amplifier.scs
zams compat filter.net --json --analysis hb --fund 1meg --harmonics 9
```

`compat` exits 0 for a supported deck, 2 for a usage error and 3 for unsupported input or an unreadable root deck. JSON includes `dialect`, `status`, `supported_idioms`, `unsupported_count`, `silent_ignores` and `cards` (file, one-based opening line, text, status, diagnostic and suggestion). Header, syntax and filename determine dialect (default `spice`).

Checks cover inactive device and model names, probes per circuit and static `.control` references in `alter` and `let`. Unreadable or encrypted blocks may halt validation.

* **Spectre** supports design-parameter DC scans, scalar `ic` and `nodeset`,
  node voltage saves, nominal resistor and capacitor models, diodes, MOS1
  and inline subcircuits. A passive model reads parameters from its declaring
  scope. An instance override reads parameters from the instance scope.
  In `simulator lang=spice` sections, use SPICE syntax for coupled inductors,
  charge and flux laws, parasitics, polynomial sources and parameterized `.if` guards.
  `zams op` honors explicit `sweep ... { dc }` blocks
  and skips inline `dc param=` scans. BSIM3v3 needs a matching OSDI provider.
  See [built-in BSIM4](pdk.md#built-in-bsim4) for supported level 54 and 14 SPICE cards.
* **HSPICE** accepts single-quoted expressions, `temper`, E-source `vol=`,
  G-source `cur=`, POLY and `.alter`. Use `zams compat DECK` to validate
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
  Supply plaintext without `.protect` or `.unprotect` markers.
* **LTspice** supports parameter list steps, measurements, coupled coils,
  `Q=` and `flux=` laws with `x` denoting capacitor voltage or winding current.
  On C, L and V, `Rser` adds a series resistor. `Rpar` and `Cpar` shunt the
  external terminals. `plotwinsize=0` requests uncompressed samples.
  For decks detected as LTspice, `compat` checks B-sources, `.func` bodies
  and `R=`, `Q=` and `flux=` laws. It flags `^` because LTspice uses Boolean
  XOR and Zams uses exponentiation. It also flags ambiguous `if(x,a,b)`
  conditions. Write `if(x>0.5,a,b)` to preserve the LTspice
  threshold when running with Zams, which tests for a nonzero condition.
* **Touchstone** reads and causally fits 1 through 64 ports.
  Each input is limited to 256 MiB and 16,000,000 complex matrix elements
  across all frequencies. Triangular data counts as a full matrix.
  Supply one terminal pair per port, in file order. For example,
  `Y1 a 0 b 0 nport file="link.s2p"`
  rejects any measured maximum singular value above `1 + 5e-4` before
  fitting. The `NPORT_NON_PASSIVE` report identifies the instance, data
  file, frequency in Hz and maximum singular value. Add `passivity=clip`
  to project each measured matrix onto the unit spectral-norm ball.
  The same option works on Spectre nport instances. Strict fits must
  reach −60 dB relative RMS error. Clipped fits must reach −50 dB against
  the projected samples. Both the total and the worst entry must pass
  on the training grid and on every fifth interior sample reserved for
  validation in captures of six or more frequencies. The fitter discards
  inferred port delays that shift phase by at most 1e-12 radians across
  the measured band. This keeps phase roundoff on a flat response from
  limiting the transient time step.
* **Lossless T lines** accept `IC=v1,i1,v2,i2` for the differential
  voltage and inward current at each port. For example,
  `T1 a 0 b 0 Z0=50 TD=5n IC=2,0,2,0` starts charged to 2 V with
  `.tran 0.1n 30n UIC`. With DC initialization the line ignores `IC`.
* **Resistive O and W lines** use the total line resistance R and capacitance
  C to refine the automatic transient fit. If `1/(2πRC)` falls below the
  first positive frequency on the propagation delay grid, the fit adds
  lower frequencies even when the skin coefficient Rs is zero.
  On LTRA models, Zams accepts the bare ngspice flags `steplimit`,
  `nosteplimit`, `nocontrol`, `lininterp`, `quadinterp`, `mixedinterp`,
  `truncnr` and `truncdontcut`. They have no effect on the fit or time stepping.
* **W and MTL lines** support one to four conductors. Give symmetric
  positive-definite L and C and positive-semidefinite loss matrices.
  The skin coefficient Rs multiplies `(1+j) sqrt(f)`. For Gd, Zams uses
  a causal Djordjevic–Sarkar dielectric with C at infinite frequency,
  corners 1 kHz and 1 THz, and `delta C = Gd ln(fhi/flo) / pi²`.
  To choose explicit MTL corners, use FLO, FHI and DCij in place of Gd.

### Numeric suffixes

SPICE ignores case. Use `meg` for 10⁶, `k` for 10³, `m` or `M` for 10⁻³, `u`, `n`, `p` and `f` for 10⁻⁶ through 10⁻¹⁵. `1mil` equals `25.4u`. Spectre scale factors are case-sensitive. For portable decks prefer exponents.

| Context | Literal | Interpretation |
| --- | --- | --- |
| SPICE device or parameter | `1000a` or `1000A` | Ambiguous and rejected. Use `1e-15` for 1000 atto or `1000amp` for 1000 amperes |
| SPICE current | `1amp` or `1mA` | 1 A or 0.001 A |
| SPICE `.meas` or `.measure` operand | `1E-3A` or `1E-3a` | Both mean 0.001 A |
| Spectre | `1000a` or `1000A` | Lowercase means 1e-15, uppercase means 1000 amperes |

### Source and model behavior

Write analysis cards with a leading dot, for example `.dc` or `.tran`.
Inside `.control` use `dc` or `tran`. End the block with `.endc`, `.endctl`
or `.endcontrol`. Outside that block, `Dc out 0 dm`
names a diode, `Tran` can name a transmission line and `Stb` can name a switch.

Both `D1 out 0` and `D1 out 0 dm` are valid. If a model-less diode's second
terminal names a declared diode model and has no other connection, Zams
reports a possible missing node at the diode card. A connected net can
share the model name.

On MOSFET and BJT cards, a bare `OFF` after the model requests the default zero-voltage Newton start.

Transients start at DC by default. `.ic V(out)=1` clamps a node during initialization. `.nodeset V(out)=1` guides nonlinear bias selection. Zams releases hints after a preliminary solve, retaining them as guesses even if that solve is singular.

`.option`, `.options` and their keys ignore case. Separate settings with spaces or commas. The equals sign is optional for `temp` and `tnom`, so `.option temp 77` and `.option temp=77` are equivalent. The last active value wins, except scalar `.temp` overrides `.options temp=`. For example, `.option trannoise_fmax=1Meg TRANNOISE_FLICKER` enables flicker and a later `.OPTIONS trannoise_flicker=off` disables it.

Transient noise keeps the full RC network by default. To opt in to inline TICER, add `.options trannoise_ticer=1` and pass an explicit `--rc-fmax` to `zams sim`. The implicit `mx` cutoff alone leaves the network intact. For example, `.trannoise fmax=500Meg` with `--rc-fmax 1G` checks the reduction through 5 GHz. The noise band edge stays at 500 MHz. The cutoff is the larger of the requested RC band edge and ten times the noise band edge.

The noise pass preserves saved nodes and both terminals of resistors with local temperatures, custom noise or nominal scaling. It skips device folding, coupling lumping, stub pruning and any pivot requiring negative mutual capacitance clipping. Saving all nodes disables reduction. Use `--verbose` or the `ticer` object in `--json-out` to check `noise_f_cut` in Hz, `noise_guard`, protection counts and rejected pivots. A reduced network uses independent noise streams keyed by branch identity, so compare noise power across topologies. With zero eliminations the original streams remain in use.
For transient noise, `sim --noise-fmax auto`, `.trannoise fmax=auto` and
`.options trannoise_fmax=auto` use `0.25 / TMAX` Hz. Give an explicit positive
finite TMAX as the fourth time on `.tran`. For example, `.tran 100p 8n 0 50p`
selects 5 GHz with `auto`. Omitting the bandwidth leaves noise off and is an
error if other noise settings are present. If a SPICE parameter named `auto`
is in scope, use `{auto}` for its value or rename it to use the keyword.
Spectre `tran noisefmax` always takes a number or expression.

With noise enabled, `sim --json-out FILE`
reports `trannoise.fmax_hz`, `noise_fmax_source` (`auto` or `explicit`) and
`cell_limited_steps` per run. The counter includes accepted steps that end
on a noise cell boundary since initialization or disk restart.

Sources accept `DC 5 AC 1` or `DC=5 AC=1`. Both forms can precede or follow `PWL FILE="drive.txt"`. A SPICE voltage or current source with only two terminals and an optional `DC` keyword defaults to zero. Use `Vm a b` as an ammeter and probe `i(Vm)` for current from `a` to `b`. Probe hierarchical source current with `i(x1.v9)` or `i(v.x1.v9)`.
For sources inside subcircuits, `.dc`, `.tf`, `.noise` and `.stb` also accept the ngspice type prefix. For example, `.dc i.x1.i2 0 1m 1m` sweeps `x1.i2`. The prefix must match the source type. A literal element with the full name takes precedence.

Inductance must be finite and positive. At DC and 0 Hz parallel windings divide current at zero flux difference. Uncoupled 1 mH and 2 mH windings carrying 3 A total take 2 A and 1 A respectively. For other inductor loops the winding that closes the loop in assembly order carries zero current. Transient and nonzero-frequency solves retain all flux terms. Add winding resistances for a physical DC split.

For a coupled pair, `m=` on one inductor divides its self inductance by `m`. Each parallel copy couples to the other winding, so the mutual inductance stays at `M = k √(L1 L2)` using the original values. For example, `L1 c 0 1m m=4`, `L2 b 0 2m` and `K1 L1 L2 0.4` give 250 µH for the primary and 565.685 µH for the mutual term. The effective coupling is 0.8. Zams rejects an indefinite inductance matrix after scaling.

Equal multipliers on both windings represent parallel copies of the whole coupled pair. Both self inductances and `M` divide by the common multiplier, keeping `k` unchanged. With unequal multipliers on both windings, the smaller multiplier counts the shared copies. ngspice 47 keeps `M` unchanged even when both windings have multipliers. Spell out the windings and their `K` cards to specify the same connections in both simulators.

Diode models accept `IS=0` for breakdown clamps and junction capacitors, including when `LEVEL=1` is implicit. Diode `IBV=0` uses unshifted `BV` onset and saturation current scaling. Omitted `IBV` defaults to 1 mA. Without `BV`, breakdown is inactive.

For level-1 BJTs, omitted `RBM` defaults to `RB` at `TNOM`. The two resistances then scale independently with temperature. `TRB1` and `TRB2` apply to `RB`, while `TRM1` and `TRM2` apply to `RBM` with or without `IRB`.

Scalar SPICE R uses a 1 pΩ jumper at zero and floors smaller magnitudes to 1 pΩ. Negative R gives active conductance without Johnson noise.

On a SPICE `.model` card, `level` and the literal `version` select the model before other fields are bound. A numeric field accepts `dw=-bias/2`, `dw={-bias/2}`, `dw='-bias/2'`, `dw="-bias/2"` and `dw={"-bias/2"}`. Use the braced spelling for portability. ngspice-47 can ignore the expression in bare double quotes. String parameters and version numbers retain their spelling, including trailing zeros. Unknown passive parameters produce a warning and remain opaque. OSDI inputs are resolved against the loaded descriptor in the scope of the declaration. Strict native device models reject unsupported keys.

Sheet resistors use `rsh * (l - 2*dlr) / (w - 2*dw)` by default. The last spelling in each pair (`dw` or `narrow`, `dlr` or `short`) wins. Both effective dimensions must be positive. Zams warns and uses `dl` only when neither `dlr` nor `short` is present. ngspice-47 ignores `dl`. For legacy decks, `.options res2dw=0` subtracts `dw`, `dlr` and `dl` once. The spellings `narrow` and `short` always apply at both edges.

Built-in resistors accept only isothermal `sw_et=0`. Set `isnoisy=0` on the model or `noisy=0` on a resistor to disable Johnson and flicker noise. Like ngspice, Zams warns about and ignores the SKY130 voltage coefficients `p2`, `q2`, `p3`, `q3`.

Magic PEX shunts such as `C65 top_c0.n1 VSUBS -1.04934f` retain their sign if the linear capacitance matrix on free nodes is positive semidefinite within roundoff. Ground paths through ideal independent voltage sources or zero-ohm jumpers fix nodes. MOS bias charge and diode `TT * GMIN` charge cannot offset negative shunts.

Only shunts store energy under common-mode motion. Per connected component their sum may be negative by at most `1e-12` times the sum of absolute shunts before cancellation. Elimination keeps shunts separate and applies coupling tolerance `1e-12` only to voltage differences. Thus `Cbig x a 1m` alone cannot offset `Cneg a 0 -0.9f`. Adding `Cpos x 0 1f` restores passivity. Check units and substrate connections on failure.

Spectre `mos1` uses the SPICE level-1 defaults of `w=100u`, `l=100u`, `vto=0`, `kp=20u` and `lambda=0`. Gate and junction capacitances default to zero. The model parameter `cj` is a density in F/m². At zero bias the drain and source capacitances are `cj * ad * m` and `cj * as * m` respectively. Each omitted area defaults to zero. For example, with `cj=1e-4` on the model, `M1 (d g s b) nm ad=10p as=20p` gives 1 fF from drain to bulk and 2 fF from source to bulk.

SPICE `nmos` and `pmos` default to level 1. MOS1 adds flicker to channel thermal noise for nonzero `KF`. An explicit `NLEV` overrides the CLI default.

- With `tox` (Meyer capacitances), the default is `NLEV=2`. The law is `KF * gm² / (Cox * W * Leff * f^AF)`, with `AF` applied to frequency.
- Without `tox`, the default is `NLEV=0`. The law is `KF * |Id|^AF / (Cox * Leff² * f)`, with `AF` applied to channel current. `NLEV=1` replaces `Leff²` with `W * Leff` in this law.

Append `ON` or `OFF` to a voltage switch model name on the instance to initialize inside the hysteresis band. Negative `VH` or `IH` selects a tanh conductance transition with that absolute half-width and `ROFF` or `RON` outside.

Unknown or invalid options fail. Compatibility options such as `acct` and `klu` warn and have no effect. `post` and `probe` preserve output format. Use `itl1` for the DC Newton iteration limit, `rshunt` or `cshunt` for resistance or capacitance from each named node to ground and `defw` for default MOS1 width. Replace unsupported ngspice `rseries` with explicit series resistors.

Node shunts can change the solved bias and the current drawn from a supply.
MOS1 saves and `dc --gm-id` tables use that bias and exclude the shunts
from the transistor's pin currents, conductances and capacitances.

`x1.b` reaches node `b` inside local instance `x1`. Nested calls inherit caller parameters. Local parameters and arguments override them. In a formal default `r={r*2}` the right-hand `r` reads the caller. SPICE expressions use the mathematical constant `pi` unless a parameter of that name is in scope.

Spectre evaluates every subcircuit argument in the caller's scope, including the multiplier `m`. With `wn=1` in the caller, `x1 (n p) stage wn=wn*4 wp=wn*8` passes 4 and 8 in either argument order. On a SPICE `X` card, an earlier argument can supply a value to a later expression.

`PULSE(V1 V2 TD TR TF PW PER)` requires only V1 and V2. Defaults are zero delay, print step for edges and stop time for width and period. Negative delay advances phase. Omit period for a one-shot or specify it to restart even an unfinished pulse.

Use `PAT(high low delay rise fall period bBITS)` for a binary sequence. All six numeric fields accept parameters, as in `PAT({vdd} 0 0 0.1n 0.1n {tb} b10)`.

Inline `PWL`, SPICE `PWL FILE=` and Spectre `type=pwl file=` linearly interpolate finite pairs at nondecreasing nonnegative times and hold the endpoint levels. Repeated times step to the last level. For a repeating `PWL` with `R=`, a print point exactly at a vertical step uses the incoming level. The next interval starts at the outgoing level. Shooting accepts `PWL(0 1.8)`. HB integrates `PWL(0 0 500n 1 1u 0) R=0` exactly and needs whole cycles without a prefix.

B-sources support `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `log10`, `sgn`, `nint`, `pwr`, `u` and `uramp`. `pwl(x,x0,y0,x1,y1,...)` interpolates linearly on strictly increasing coordinates and extrapolates end segments. `ddt(expr)` differentiates in time, yielding zero at DC and multiplying by jω in AC.

Precedence falls from powers (`^`, `**`) through unary signs and `!`, products/division/remainder (`%`), sums/differences, comparisons, `&&`, `||`, then `?:`. Powers associate left to right, as do all comparisons (`==`, `!=`, `<`, `<=`, `>`, `>=`). With `cmd` at 1 V and `sense` at 2 V, `v(cmd)==v(sense)>0.5` compares equality first and gives 0. `v(cmd)==(v(sense)>0.5)` gives 1. `nint` rounds ties to even.

In behavioral sources a sign after `^` or `**` applies to the following power chain. For example, `2^-3^2` means `2^(-(3^2))` and gives 1/512. In `.param` the same expression means `(2^-3)^2` and gives 1/64. Use explicit parentheses when sharing a formula between the two contexts.

E/G take a node pair (`a 0`, `(a 0)` or `(a,0)`) and gain. F/H take a controlling branch and gain. F, H and W accept both `x1.vs` and `v.x1.vs` for the controlling voltage source `Vs` in instance `X1`. For `POLY(n)`, supply n pairs or branches, then coefficients in ascending total degree. `m=` scales output currents for F, B with `I=`, and linear, TABLE or VALUE G.

## Sweeps and measurements

- <a id="element-and-temperature-sweeps"></a> [Element and temperature sweeps](sweeps.md#element-and-temperature-sweeps)
- <a id="dc-list-sweeps"></a> [DC list sweeps](sweeps.md#dc-list-sweeps)
- <a id="spectre-monte-carlo"></a> [Spectre Monte Carlo](sweeps.md#spectre-monte-carlo)
- <a id="control-blocks-and-batch-output"></a> [Control blocks and batch output](sweeps.md#control-blocks-and-batch-output)
- <a id="find-when-and-deriv-measurements"></a> [FIND, WHEN and DERIV measurements](sweeps.md#find-when-and-deriv-measurements)
- <a id="initial-conditions"></a> [Initial conditions](sweeps.md#initial-conditions)
- <a id="transient-verification-with-ngspice"></a> [Transient verification with ngspice](sweeps.md#transient-verification-with-ngspice)

## IEEE 1481 SPEF hierarchical pins

From the example directory, `zams dc --netlist route.sp --parasitics route.spef --probe 'i(vsrc)'` gives −0.5 mA. The [SPEF](../crates/zams-cli/examples/route.spef) maps `*1|*2:*3` to a nested pin. Its 1 kΩ series segment doubles the original resistance. Preserve the divider, delimiter, units, name map and port connections.

`--parasitics FILE` also stamps DSPF RC networks. Each SPEF `*D_NET` or DSPF `*|NET` must have a unique canonical name after expansion. Put parallel resistors in the same block. For standalone reduction check `zams pdk rc --help` or [export a passive macromodel](pdk.md#passive-rc-export).

With `--parasitics`, each SPEF `*GROUND_NETS` entry refers to node 0 unless the deck has a terminal on that net. For example, `*GROUND_NETS VSS` connects a capacitor's `VSS` plate to 0 in a deck without `VSS`. A deck with `Rret VSS 0 1k` keeps the capacitor on `VSS` and the return resistance in circuit.

### DSPF device ownership

With `--parasitics FILE` the deck owns devices and the extraction supplies RC. Check warnings for ignored devices and missing instance pins. The `emir --dspf` alias keeps this behavior.

An internal net such as `*|NET X1/n` inherits the enclosing SPICE instance multiplier, including parent multipliers. With `m=2`, two copies contribute twice the capacitance and half the equivalent resistance. EMIR checks the current in one physical wire. A top-level net feeding both copies stays shared.

For SPEF coupling between a shared net and a descendant, Zams uses the descendant's cumulative multiplier even when only the shared net lists the capacitor. Mirrored entries count once in either `*D_NET` order. For example, 10 fF between `vdd` and `X1/n` with `m=2` contributes 20 fF. If the child has no `*D_NET` block, declare `*DIVIDER /` and use the full net path. Coupling between unrelated instances requires equal cumulative multipliers.

Use `zams dc inv.sp --dspf inv.dspf --probe 'v(out)'` to take devices and RC from one flat DSPF cell. Alternatively put `.dspf_include "inv.dspf" cell=inv` in the deck, relative to the declaring file. Add `inst=xtop.x3` for one occurrence. Repeat cards for separate targets. Plain `.include` retains SPICE semantics.

The target definition, its device body and the selected instance path must be unconditional. Other subcircuits can use `.if`. Port names and order must agree. Keep the model, parameter and function declarations in the schematic. Include the complete device body in the DSPF Instance Section and identify terminal taps with `*|I`. For an X instance, use the called subcircuit's formal port name or its one-based position. A matching port name takes precedence. Include schematic passives and sources with matching values and parameters. List extraction-only dummies explicitly, for example `allow_extra=md1,md2`.

DSPF and SPEF MOS terminals accept `D`/`DRN`/`DRAIN`, `G`/`GATE`, `S`/`SRC`/`SOURCE` and `B`/`BULK`, or positions 1 through 4. Matching ignores case and preserves tap names such as `M1:DRN`. DSPF Instance Section cards can end with `$X=1.0 $Y=2.0`, `$ text` or `; text`. A comment ends at the physical line break, so a following `+` line can continue the card.

Use numeric MOS geometry and unit scale. Finger suffixes such as `@2` are folded for the width check, which sums W × NF × M. Repeat any schematic `nf`, `m`, `sa`, `sb` and `sd` on the extracted cards. Extracted junction areas and perimeters can replace schematic values. A geometry-only MOS card inherits electrical parameters such as `delvto={dv}`, `temp`, `dtemp`, `nrd` and `nrs`. Conflicting values produce `STITCH-005`. For split fingers, specify junction geometry and resistance squares on each finger if present in the schematic. To share a random threshold offset across fingers, define it in a schematic `.param` and reference it by name. Omitting an inline random draw from a split device produces `STITCH-005`.

Keep extracted RC branches before the Instance Section. R and C cards can continue on lines beginning with `+`. A named `*|GROUND_NET` connects extracted RC to node 0 unless it names a formal port or a driven global return. As with `--parasitics`, a resistor to ground alone or in parallel with a current source does not establish a voltage drive. Ownership, geometry, connectivity and dialect errors produce `STITCH-001` through `STITCH-007` and exit 3.

`--collapse-shorts` contracts eligible taps below 1 µΩ, with a cumulative limit of 1 µΩ per connected component. Check `collapsed_count` and `max_component_ohm`. Analyses requiring the original segments reject this option with `STITCH-008`.

Qualification covers extracted SPICE cases from Magic and KLayout and a Zams DSPF round trip derived from OpenRCX SPEF. Commercial DSPF coverage uses synthetic dialect fixtures only.

## Recordings and restart

- `sim --wave-out out.zwf` stores indexed XWF2 (requires `--probe` or a deck `.print`, `.save`, or `.probe` card; `.meas` alone selects no signals). `--wave-grid print` is the default; `accepted` includes initial bias and accepted solver endpoints (prefer in-deck `.meas tran` or `--wave-grid accepted` for tight crossing times). The grid also applies to `--raw-out`. At an accepted switch event, RAW keeps the settled value and XWF2 records both sides of the discontinuity. [Query](cli.md#waveforms) returns samples. Zoom returns bounds and accepts an empty window.
- Use `--raw-out out.raw` for SPICE3 binary plots, adding `--raw-ascii` for text. Direct `-o out.fst` requires a single transient trace. Use RAW for waveform plots and JSON for STB, XF and RF.
- For one transient, `sim --save-state state.bin --save-at 1e-9` saves at the first accepted endpoint at or after the target. `--restart state.bin` emits samples strictly after it. Keep solver settings fixed.

### XWF2 file layout

The [XWF2 writer](../crates/zams-cli/src/xwf2.rs) stores multibyte fields in little-endian order.

1. The header starts with `ZAMSWF2\0`, two u32 values for column count and group capacity, then length-prefixed UTF-8 labels.
2. Each row group stores one block per column. The first byte selects raw binary64 (0), a repeated value (1), XOR deltas (2) or decimal integer deltas (3). Both delta encodings use LZ4.
3. Each column has a min/max segment tree with `2 × groups − 1` entries. Each entry holds a u64 offset, a u32 byte count and two binary64 bounds. Blocks and tree entries each end with a u64 FNV-1a checksum.
4. The run directory stores a u64 first-row index per run. A u64 metadata checksum precedes the footer, which stores the tree offset, row count and run count as u64 values followed by `XWF2MET!`.

## Incremental AMS

Save `rc.sp` from the [standalone RC example](#standalone-rc-example), then run this twice from that directory.

```sh
zams check --netlist rc.sp --probe 'v(out)' --incremental --cache-dir ./cache \
  --prefix-time 1e-6 --verify-cold --determinism-threads 1,4 --json
```

Pick a cut strictly inside the transient, before any edit. A changed PWL endpoint can alter the slope before the cut. Reuse binds build, solver settings, worker count, topology, model identities, source history through the cut, sweep coordinates, probes and measurements. The cache keeps up to 128 checkpoints. `cache_hit` requires every point and worker count to resume.

`--verify-cold` compares the entire CSV hash against a fresh run with the same cut. Without it, hit speedups use the saved prefix time to estimate cold time. For HDL replay see [coupled boundaries](cosim.md#reuse-a-coupled-boundary).
