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

Start a SPICE file with a title. Use `0` for ground, `*` for a comment line, `+` for continuation and `.end` to finish. Write element name, ordered nodes, then value or model and parameters. A source current is positive from its first node to its second. Use `X` for a subcircuit instance and keep its terminal order identical to `.subckt`.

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

Use `.include "models.sp"` for a file or `.lib "models.lib" tt` for a section. Nested paths resolve relative to their containing file. Match model family and geometry units before [loading a PDK](pdk.md). Native `pre_osdi` directives load executable code.

Spectre starts with `simulator lang=spectre`. Put nodes in parentheses, use named device types and arguments, and give analyses instance names. For example, save as `bias.scs` and run `zams dc --netlist bias.scs --probe 'v(out)'` for 0.5 V.

```text
simulator lang=spectre
parameters r=1k
bias (top 0) vsource dc=1
upper (top out) resistor r=r
lower (out 0) resistor r=r
```

Spectre source parameters `mag` and `pacmag` default to zero. A phase alone supplies no excitation. In Spectre expressions, `2**3**2` evaluates to 512, `-2**2` to 4 and `2==1<1` to 0. SPICE keeps left-associative powers.

See [Spectre and HSPICE examples](../crates/zams-cli/examples/commercial.md).

### Deck compatibility

`zams compat DECK [--json]` checks declared analyses across includes, subcircuits and sweeps. Use trusted decks. Validation may load OSDI libraries and skips convergence checks.

```sh
zams compat amplifier.scs
zams compat filter.net --json --analysis hb --fund 1meg --harmonics 9
```

Exit codes are 0 success, 1 unsupported and 2 unreadable root deck. JSON includes `dialect`, `status`, `supported_idioms`, `unsupported_count`, `silent_ignores` and `cards` (file, one-based opening line, text, status, diagnostic and suggestion). Header, syntax and filename determine dialect (default `spice`).

Checks cover inactive device and model names, probes per circuit and static `.control` references in `alter` and `let`. Unreadable or encrypted blocks may halt validation.

* **Spectre** supports design-parameter DC scans, scalar `ic` and `nodeset`,
  node voltage saves, nominal resistor and capacitor models, diodes, MOS1
  and inline subcircuits. `zams op` honors explicit `sweep ... { dc }` blocks
  and skips inline `dc param=` scans. BSIM3v3 needs a matching OSDI provider.
  See [built-in BSIM4](pdk.md#built-in-bsim4) for supported level 54 and 14 SPICE cards.
* **HSPICE** accepts single-quoted expressions, `temper`, E-source `vol=`,
  G-source `cur=`, POLY and `.alter`. The `accurate` preset supplies
  `reltol=1e-5 abstol=1e-13 vntol=1e-7` unless explicitly set. Output
  controls `post`, `probe` and `ingold` retain the selected Zams output format.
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
  validation in captures of six or more frequencies.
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

Transients start at DC by default. `.ic V(out)=1` clamps a node during initialization. `.nodeset V(out)=1` guides nonlinear bias selection. Zams releases hints after a preliminary solve, retaining them as guesses even if that solve is singular.

`.option`, `.options` and their keys ignore case. Separate settings with spaces or commas. The last active value wins, except scalar `.temp` overrides `.options temp=`. For example, `.option trannoise_fmax=1Meg TRANNOISE_FLICKER` enables flicker and a later `.OPTIONS trannoise_flicker=off` disables it.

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

Sources accept `DC 5 AC 1` or `DC=5 AC=1`. Probe hierarchical source current with `i(x1.v9)` or `i(v.x1.v9)`.

Inductance must be finite and positive. At DC and 0 Hz parallel windings divide current at zero flux difference. Uncoupled 1 mH and 2 mH windings carrying 3 A total take 2 A and 1 A respectively. For other inductor loops the winding that closes the loop in assembly order carries zero current. Transient and nonzero-frequency solves retain all flux terms. Add winding resistances for a physical DC split.

Diode `IBV=0` uses unshifted `BV` onset and saturation current scaling. Omitted `IBV` defaults to 1 mA. Without `BV`, breakdown is inactive.

Built-in resistors accept only isothermal `sw_et=0`. Set `isnoisy=0` on the model or `noisy=0` on a resistor to disable Johnson and flicker noise. Like ngspice, Zams warns about and ignores the SKY130 voltage coefficients `p2`, `q2`, `p3`, `q3`.

Magic PEX shunts such as `C65 top_c0.n1 VSUBS -1.04934f` retain their sign if the linear capacitance matrix on free nodes is positive semidefinite within roundoff. Ground paths through ideal independent voltage sources or zero-ohm jumpers fix nodes. MOS bias charge and diode `TT * GMIN` charge cannot offset negative shunts.

Only shunts store energy under common-mode motion. Per connected component their sum may be negative by at most `1e-12` times the sum of absolute shunts before cancellation. Elimination keeps shunts separate and applies coupling tolerance `1e-12` only to voltage differences. Thus `Cbig x a 1m` alone cannot offset `Cneg a 0 -0.9f`. Adding `Cpos x 0 1f` restores passivity. Check units and substrate connections on failure.

Spectre `mos1` uses the SPICE level-1 defaults of `w=100u`, `l=100u`, `vto=0`, `kp=20u` and `lambda=0`. Gate and junction capacitances default to zero. The model parameter `cj` is a density in F/m². At zero bias the drain and source capacitances are `cj * ad * m` and `cj * as * m` respectively. Each omitted area defaults to zero. For example, with `cj=1e-4` on the model, `M1 (d g s b) nm ad=10p as=20p` gives 1 fF from drain to bulk and 2 fF from source to bulk.

SPICE `nmos` and `pmos` default to level 1. MOS1 adds flicker to channel thermal noise for nonzero `KF`. Default `NLEV=0` uses `KF * |Id|^AF / (Cox * Leff² * f)`. `NLEV=1` substitutes channel area for `Leff²`. For the ngspice-47 default, use `NLEV=2`, giving `KF * gm² / (Cox * W * Leff * f^AF)`.

Append `ON` or `OFF` to a voltage switch model name on the instance to initialize inside the hysteresis band. Negative `VH` or `IH` selects a tanh conductance transition with that absolute half-width and `ROFF` or `RON` outside.

Unknown or invalid options fail. Compatibility options such as `acct` and `klu` warn and have no effect. `post` and `probe` preserve output format. Use `itl1` for the DC Newton iteration limit, `rshunt` or `cshunt` for resistance or capacitance from each named node to ground and `defw` for default MOS1 width. Replace unsupported ngspice `rseries` with explicit series resistors.

`x1.b` reaches node `b` inside local instance `x1`. Nested calls inherit caller parameters. Local parameters and arguments override them. In a formal default `r={r*2}` the right-hand `r` reads the caller.

`PULSE(V1 V2 TD TR TF PW PER)` requires only V1 and V2. Defaults are zero delay, print step for edges and stop time for width and period. Negative delay advances phase. Omit period for a one-shot or specify it to restart even an unfinished pulse.

Inline `PWL` linearly interpolates finite pairs at nondecreasing nonnegative times and holds the endpoint levels. Repeated times step to the last level. Shooting accepts `PWL(0 1.8)`. HB integrates `PWL(0 0 500n 1 1u 0) R=0` exactly and needs whole cycles without a prefix.

B-sources support `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `log10`, `sgn`, `nint`, `pwr`, `u` and `uramp`. `pwl(x,x0,y0,x1,y1,...)` interpolates linearly on strictly increasing coordinates and extrapolates end segments. `ddt(expr)` differentiates in time, yielding zero at DC and multiplying by jω in AC.

Precedence falls from powers (`^`, `**`) through unary signs and `!`, products/division/remainder (`%`), sums/differences, comparisons, `&&`, `||`, then `?:`. Powers associate left to right, as do all comparisons (`==`, `!=`, `<`, `<=`, `>`, `>=`). With `cmd` at 1 V and `sense` at 2 V, `v(cmd)==v(sense)>0.5` compares equality first and gives 0. `v(cmd)==(v(sense)>0.5)` gives 1. `nint` rounds ties to even.

E/G take a node pair (`a 0`, `(a 0)` or `(a,0)`) and gain. F/H take a controlling branch and gain. For `POLY(n)`, supply n pairs or branches, then coefficients in ascending total degree. `m=` scales output currents for F, B with `I=`, and linear, TABLE or VALUE G.

## Element and temperature sweeps

`.step R1 1k 3k 1k` runs the analysis at 1, 2 and 3 kΩ. A bare name selects a top-level independent source, scalar R/C/L instance or parameter. Use `.step param R1 ...` for a parameter sharing an element name. Unknown targets stop the run.

Transient analyses reject direct steps like `.step V1` or `.step I1` on `PULSE`, `SIN`, `PWL` (including `PWL FILE=`), `EXP`, `SFFM` and `AM` sources. To sweep an amplitude, use `.param amp=1`, `V1 in 0 PULSE(0 {amp} 0 1n 1n 5n 10n)` and `.step param amp list 1 3`. In DC analyses a direct source step sets the bias.

`.dc R1 1k 3k 1k` sweeps nominal resistance and `.dc temp 27 127 50` sweeps temperature in °C. Zams rebuilds each point to apply temperature coefficients. Measurements use the full curve, so `.meas dc mid find v(out) at=77` reads the 77 °C point.

Spectre waveform sources use `dc` for DC and AC bias. For `type=sine`, `sinedc` sets the transient and harmonic-balance offset, defaulting to `dc`. Direct execution sweeps only analyses inside the `sweep` braces. Others retain nominal values. Interleaved `alter` cards affect subsequent analyses.

Scalar SPICE R uses a 1 pΩ jumper at zero and floors smaller magnitudes to 1 pΩ. Negative R gives active conductance without Johnson noise.

The SPICE fields `short` and `narrow` specify offsets per side, giving `rsh * (l - 2*short) / (w - 2*narrow)`. For SKY130 HSA models that specify `dl` and `dw` per side, add `.options res2dw=1` to the deck. These fields then give `rsh * (l - 2*dl) / (w - 2*dw)`. Omit the option or set `res2dw=0` to subtract `dl` and `dw` once. In either mode, `dlr` is an alias for `dl`, and both effective dimensions must be positive.

Restating `.tran`, `.dc` or `.ac` replaces that analysis for the case. An alternate `.ic` overrides only the specified nodes. Spectre expressions can read `temp` and `tnom` in degrees Celsius. Both default to 27. An operating temperature sweep or alter updates `temp`.

## Control blocks and batch output

For `zams -b circuit.sp`, put solver options first. Issue analyses inside `.control` or use `run` with deck analyses. This example assumes `.tran` and node `out`.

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

Across `.step` and `.alter`, `meas` measures each run and `let p=v(out)*2` computes a separate vector for each plot. `write` saves every RAW plot and `wrdata` concatenates text rows in run order. Use `setplot` to select one plot.

Use separate directories for independent runs. Batch `-r FILE.raw` overrides deck writes. Batch defaults to the deck stem plus `.raw`. Use `.save all` or explicit signals, and `.option savecurrents` for branch currents. Without `--probe`, `sim` uses `.print`, `.save` and `.probe` in deck order. Move loops, conditionals, `let` and `alterparam` to a host script.

A constant signal produces an undefined THD error. For a varying signal with an unresolved fundamental, deck `.four` retains the other harmonics and reports THD as `NaN` in text and `null` in JSON.

### DC list sweeps

`.dc Vin LIST 0 2 2 1 0` retains both visits to 2 V and the reversal. A linear sweep uses `.dc Vin 0 2 0.1`. Nested axes report the outer coordinate before the inner one. `.step param rload list 1k 2k` repeats the analysis with each load. Declare the parameter or reference it in an expression. `.temp -40 27 125` adds temperature points. Each `.alter` starts from the original case (`alter=0`). Keep the combined [grid under the allocation limit](limits.md#pre-allocation-point-limits).

### FIND, WHEN and DERIV measurements

| Card | Result |
| --- | --- |
| `.meas tran sample FIND V(out) WHEN V(in)=1 RISE=1` | Output at first rising 1 V input |
| `.meas tran last_edge WHEN V(out)=250m CROSS=LAST` | Last crossing time in seconds |
| `.meas tran slew DERIV V(out) AT=3n` | Slope from bracketing accepted samples, V/s |
| `.meas dc first FIND V(out) AT=1` | Output at source value 1 |

Use `RISE`, `FALL` or `CROSS` to disambiguate repeated crossings. Direct `--json` reports per-run measurements in `runs`. Check exit status and diagnostics for nulls. For a version 1 transient report use `sim --json-out -`.

### Initial conditions

`.tran TPRINT TSTOP [TSTART [TMAX]]` defaults to DC startup with optional clamps like `.ic V(out)=0`. Trailing `UIC`, `sim --uic` or Spectre `skipdc=yes` uses `.ic` and capacitor/inductor `ic=` values, defaulting to zero. Parallel inductors preserve their initial flux difference under UIC. DC sets it to zero. See [OSDI startup limits](limits.md#transient-startup-and-thermal-limits) and the [ring startup pulse](limits.md#transient-ic-and-uic-on-foundry-osdi-mos-circuits).

### Transient verification with ngspice

Transient `WHEN V(a)=V(b) RISE=1` finds the first rising zero crossing of `V(a)-V(b)`. The right side accepts expressions like `'2*V(b)'` with two distinct probes maximum across both sides. Direct measurements and `wave meas` subtract before interpolating.

Transient queries use print times and stop time. Recordings include the initial state if `TSTART` is zero. For fresh UIC runs, compare from the first positive print time because ngspice omits time zero.

With ngspice available, run `zams sim --netlist divider.sp --probe 'v(out)' --verify-ngspice` from the example directory. Keep source, units and time grid fixed. For saved reference CSVs use the [check manifest](cli.md#check-manifest-v2).

### Spectre Monte Carlo

The [statistical divider](../crates/zams-cli/examples/divider.scs) gives both legs a shared process parameter and correlated local mismatch. `--variation process` keeps the ideal ratio fixed. See [seeded variation](analyses.md#variation-and-yield).

## IEEE 1481 SPEF hierarchical pins

From the example directory, `zams dc --netlist route.sp --parasitics route.spef --probe 'i(vsrc)'` gives −0.5 mA. The [SPEF](../crates/zams-cli/examples/route.spef) maps `*1|*2:*3` to a nested pin. Its 1 kΩ series segment doubles the original resistance. Preserve the divider, delimiter, units, name map and port connections.

`--parasitics FILE` also stamps DSPF RC networks. Each SPEF `*D_NET` or DSPF `*|NET` must have a unique canonical name after expansion. Put parallel resistors in the same block. For standalone reduction check `zams pdk rc --help` or [export a passive macromodel](pdk.md#passive-rc-export).

### DSPF device ownership

With `--parasitics FILE` the deck owns devices and the extraction supplies RC. Check warnings for ignored devices and missing instance pins. The `emir --dspf` alias keeps this behavior.

Use `zams dc inv.sp --dspf inv.dspf --probe 'v(out)'` to take devices and RC from one flat DSPF cell. Alternatively put `.dspf_include "inv.dspf" cell=inv` in the deck, relative to the declaring file. Add `inst=xtop.x3` for one occurrence. Repeat cards for separate targets. Plain `.include` retains SPICE semantics.

Port names and order must agree. Keep the model, parameter and function declarations in the schematic. Include the complete device body in the DSPF Instance Section and identify terminal taps with `*|I`. Include schematic passives and sources with matching values and parameters. Keep extracted RC branches before the Instance Section. A named `*|GROUND_NET` connects extracted RC to node 0 unless it names a formal port or a driven global return. As with `--parasitics`, a resistor to ground alone or in parallel with a current source does not establish a voltage drive. Use numeric MOS geometry and unit scale. Finger suffixes such as `@2` are folded for the width check, which sums W × NF × M. List extraction-only dummies explicitly, for example `allow_extra=md1,md2`. Ownership, geometry, connectivity and dialect errors produce `STITCH-001` through `STITCH-007` and exit 3.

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
