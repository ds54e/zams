# SPICE and Spectre netlists

## Do this first

Without a checkout, skip to the [standalone RC example](#standalone-rc-example) below. From a checkout, simulate the [divider](../crates/zams-cli/examples/divider.sp) and inspect the last 250 mV crossing at 3.5 ns.

```sh
cd crates/zams-cli/examples
zams dc --netlist divider.sp --probe 'v(out)'
zams sim --netlist divider.sp --probe 'v(out)' --wave-out divider.zwf --json-out stats.json
zams wave find divider.zwf --probe 'v(out)' --cross 0.25
```

<a id="standalone-rc-example"></a>

Standalone RC deck (`τ = 1 µs`, `0.63 V` at `1 µs`, `0.5 V` crossing at `~0.70 µs`):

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

### Deck compatibility

Run `zams compat DECK [--json]` before solving a trusted SPICE or Spectre deck.
The command reads includes, elaborates sweep points and builds circuits. This
can load native OSDI libraries. It does not run the numerical analysis or
guarantee convergence.

```sh
zams compat amplifier.scs
zams compat filter.net --json
```

Exit status 0 means the deck passed validation. Unsupported input returns 1
and still produces a report. JSON includes `dialect`, `status`, `supported_idioms`,
`unsupported_count`, `silent_ignores` and `cards`. Each card has a file, one-based
line, text, status, diagnostic and suggestion. The report uses the opening
line of a continued statement. It checks device and model names in inactive
SPICE and Spectre branches and unused subcircuits. It resolves output and
measurement probes against each circuit it builds. An unreadable or encrypted
block can stop validation at its first error. Correct it and rerun the check.
Dialect detection uses the language header, characteristic syntax and
filename hints. Shared syntax falls back to `spice`.

* **Spectre** supports design-parameter DC scans, scalar `ic` and `nodeset`,
  node voltage saves, nominal resistor and capacitor models, diodes, MOS1
  and inline subcircuits. BSIM3v3 and BSIM4 require matching OSDI providers.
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
* **Touchstone** samples allow a maximum scattering gain of one plus
  `1e-5` for rounding. A `NPORT_NON_PASSIVE` report identifies the
  instance, data file, frequency in Hz and maximum singular value.

### Numeric suffixes

SPICE ignores case. Use `meg` for 10⁶, `k` for 10³, `m` or `M` for 10⁻³, `u`, `n`, `p` and `f` for 10⁻⁶ through 10⁻¹⁵. `1mil` equals `25.4u`. Spectre scale factors are case-sensitive. For portable decks prefer exponents.

| Context | Literal | Interpretation |
| --- | --- | --- |
| SPICE device or parameter | `1000a` or `1000A` | Ambiguous and rejected. Use `1e-15` for 1000 atto or `1000amp` for 1000 amperes |
| SPICE current | `1amp` or `1mA` | 1 A or 0.001 A |
| SPICE `.meas` or `.measure` operand | `1E-3A` or `1E-3a` | Both mean 0.001 A |
| Spectre | `1000a` or `1000A` | Lowercase means 1e-15, uppercase means 1000 amperes |

### Source and model behavior

By default, transient analysis starts from a DC operating point. Use `.ic V(out)=1` to hold a node at 1 V during initialization or `.nodeset V(out)=1` to steer a nonlinear circuit toward one of several operating points. Zams holds the hinted voltages during a preliminary solve, then releases them before solving for the reported bias. A hint that makes the preliminary solve singular still serves as a starting guess.

The `.option` and `.options` directives and option names are case-insensitive. Separate settings with spaces or commas. If a name repeats within a card or across cards, the last active setting wins. A scalar `.temp` takes precedence over `.options temp=` in either order. For example, `.option trannoise_fmax=1Meg TRANNOISE_FLICKER` enables flicker noise and a later `.OPTIONS trannoise_flicker=off` disables it.

Independent sources accept both `DC 5 AC 1` and `DC=5 AC=1`. A hierarchical voltage source current can be written as `i(x1.v9)` or `i(v.x1.v9)`.

SPICE `nmos` and `pmos` models default to level 1. MOS1 noise includes channel thermal noise and, for nonzero `KF`, flicker noise. ZAMS defaults to `NLEV=0`, using `KF * |Id|^AF / (Cox * Leff² * f)`. `NLEV=1` replaces `Leff²` with channel area. Use `NLEV=2` for the ngspice-47 default, which uses `KF * gm² / (Cox * W * Leff * f^AF)`.

A voltage switch accepts an optional `ON` or `OFF` after the model name to select the initial state inside the hysteresis band. Negative `VH` or `IH` selects a continuous tanh transition in conductance. The absolute value sets the half-width around the threshold. Outside the band the switch uses `ROFF` or `RON`.

Zams rejects unknown `.options` names and invalid values with an error. It warns and ignores recognized compatibility settings such as `acct` and `klu`. The `post` and `probe` options leave the selected output format unchanged. Use `itl1` to set the Newton iteration limit for a standard DC solve. The `rshunt` and `cshunt` options add a resistance or capacitance from each named voltage node to ground. The `defw` option supplies the default channel width for SPICE level 1 MOSFETs. To model winding resistance, place a resistor in series with each inductor. Zams does not support ngspice’s `rseries` option.

A terminal such as `x1.b` connects to internal node `b` when `x1` names a subcircuit instance in the current scope. Nested calls inherit parameters from their caller. Local parameters and explicit arguments take precedence. In a formal default such as `r={r*2}`, the right-hand `r` reads the caller's value.

A SPICE pulse needs only two levels. In `PULSE(V1 V2 TD TR TF PW PER)`, omitted trailing arguments default to zero delay, the transient print step for each edge and the transient stop time for both width and period. An omitted period allows a one-shot pulse to remain high through the end of the run. A negative delay advances the phase. An explicit period starts the next cycle even if the previous pulse has yet to finish.

Inline `PWL` takes finite time/value pairs in nondecreasing order with nonnegative times. Consecutive pairs at the same time form a vertical step to the last specified level. The source interpolates linearly between points and holds the first and last levels outside the list.

B-source functions include `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `log10`, `sgn`, `nint`, `pwr`, `u` and `uramp`. Use `pwl(x,x0,y0,x1,y1,...)` for piecewise-linear interpolation with strictly increasing input coordinates. The first and last segments extend beyond the supplied range. Use `ddt(expr)` for the time derivative. It gives zero at DC and multiplies the small-signal response of its argument by jω in AC.

From highest to lowest precedence, expressions use powers (`^`, `**`), unary signs and logical NOT (`!`), multiplication, division and remainder (`%`), addition and subtraction, comparisons, `&&`, `||`, then the conditional operator (`?:`). Powers associate left to right. The `nint` function rounds exact halves to the nearest even integer. All six comparisons (`==`, `!=`, `<`, `<=`, `>`, `>=`) share one level and associate left to right. With `cmd` at 1 V and `sense` at 2 V, `v(cmd)==v(sense)>0.5` evaluates as `(v(cmd)==v(sense))>0.5` and returns 0. Write `v(cmd)==(v(sense)>0.5)` to compare against the threshold result and get 1.

E/G use a pair of control nodes and a gain. The pair can be written as `a 0`, `(a 0)` or `(a,0)`. F/H use a named controlling branch and a gain. The `m=` multiplier scales the output current of F, B with `I=`, and linear, TABLE or VALUE forms of G. All four accept `POLY(n)` followed by n controlling node pairs for E/G or n branch names for F/H, then the coefficients in ascending total degree.

## Element and temperature sweeps

Use `.step R1 1k 3k 1k` to run the selected analysis at 1, 2 and 3 kΩ. A bare name can select a top-level independent source, scalar R/C/L instance or parameter. Use `.step param R1 ...` to select a parameter that shares its name with an element. Unknown targets stop the run.

For a single DC axis, `.dc R1 1k 3k 1k` changes the nominal resistance and `.dc temp 27 127 50` sets the operating temperature in degrees Celsius. Zams rebuilds the circuit at each point to apply temperature coefficients.

On a waveform source, `dc` sets the operating point used for DC and AC. For `type=sine`, the transient and harmonic-balance offset defaults to `dc`. Set `sinedc` to choose a different offset. In direct execution, analyses inside a `sweep` block run at the selected coordinates. Analyses outside the braces retain their nominal values. Interleaved `alter` cards change the circuit for subsequent analyses.

A scalar SPICE R card with zero resistance acts as a 1 pΩ jumper. Smaller nonzero magnitudes also use a 1 pΩ magnitude floor. Negative values model active conductance without passive thermal noise.

The SPICE fields `short` and `narrow` specify offsets per side, giving `rsh * (l - 2*short) / (w - 2*narrow)`. For SKY130 HSA models that specify `dl` and `dw` per side, add `.options res2dw=1` to the deck. These fields then give `rsh * (l - 2*dl) / (w - 2*dw)`. Omit the option or set `res2dw=0` to subtract `dl` and `dw` once. In either mode, `dlr` is an alias for `dl`, and both effective dimensions must be positive.

Restating `.tran`, `.dc` or `.ac` replaces that analysis for the case. An alternate `.ic` overrides only the specified nodes. Spectre expressions can read `temp` and `tnom` in degrees Celsius. Both default to 27. An operating temperature sweep or alter updates `temp`.

## Control blocks and batch output

For `zams -b circuit.sp`, use a deck analysis and `run` or issue the analysis inside `.control`. Put solver options before the first analysis. The block below assumes a `.tran` card and an output node.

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

`write` creates a RAW plot and `wrdata` writes text vectors. Use distinct working directories for independent runs. Batch `-r FILE.raw` overrides deck writes. Without another destination batch defaults to the deck stem plus `.raw`. Use `.save all` or explicit signals, and `.option savecurrents` for branch currents. For `sim` without `--probe`, `.print`, `.save` and `.probe` select signals in deck order. Move loops, conditionals, `let` and `alterparam` to a host script.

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

`.tran TPRINT TSTOP [TSTART [TMAX]]` usually starts with a DC solve. `.ic V(out)=0` can clamp a node during that solve. Trailing `UIC`, `sim --uic` or Spectre `skipdc=yes` skips it and uses `.ic` and capacitor/inductor `ic=` values, with unassigned storage initially zero. For OSDI models, review [startup limits](limits.md#osdi-transient-and-thermal-limits-in-v0160) before combining node `.ic` with `uic`. If a ring fails to start, try the [pulse startup recipe](limits.md#transient-ic-and-uic-on-foundry-osdi-mos-circuits).

### Transient verification with ngspice

A standalone transient `WHEN` can also compare two probes. For example,
`WHEN V(a)=V(b) RISE=1` measures the first rising zero crossing of
`V(a)-V(b)`. The right side can be an expression such as `'2*V(b)'`
using up to two distinct probes across both sides. Both direct measurements
and `wave meas` evaluate the difference at each sample before interpolation.

Standalone transient queries use print times and the stop time. Recordings include the initial state for zero `TSTART`. For a fresh UIC run, verify on the print grid starting at the first positive time because ngspice omits the zero-time row.

With ngspice available, run `zams sim --netlist divider.sp --probe 'v(out)' --verify-ngspice` from the example directory. Keep source, units and time grid fixed. For saved reference CSVs use the [check manifest](cli.md#check-manifest-v2).

### Spectre Monte Carlo

The [statistical divider](../crates/zams-cli/examples/divider.scs) gives both legs a shared process parameter and correlated local mismatch. `--variation process` keeps the ideal ratio fixed. See [seeded variation](analyses.md#variation-and-yield).

## IEEE 1481 SPEF hierarchical pins

From the example directory, `zams dc --netlist route.sp --parasitics route.spef --probe 'i(vsrc)'` gives −0.5 mA. The [SPEF](../crates/zams-cli/examples/route.spef) maps `*1|*2:*3` to a nested pin. Its 1 kΩ series segment doubles the original resistance. Preserve the divider, delimiter, units, name map and port connections.

`--parasitics FILE` also stamps DSPF RC networks. Each SPEF `*D_NET` or DSPF `*|NET` must have a unique canonical name after expansion. Put parallel resistors in the same block. For standalone reduction check `zams pdk rc --help`.

## Recordings and restart

- `sim --wave-out out.zwf` stores indexed XWF2 (requires `--probe` or a deck `.print`, `.save`, or `.probe` card; `.meas` alone selects no signals). `--wave-grid print` is the default; `accepted` includes initial bias and accepted solver endpoints (prefer in-deck `.meas tran` or `--wave-grid accepted` for tight crossing times). The grid also applies to `--raw-out`. [Query](cli.md#waveforms) returns samples. Zoom returns bounds and accepts an empty window.
- Use `--raw-out out.raw` for SPICE3 binary plots, adding `--raw-ascii` for text. Direct `-o out.fst` requires a single transient trace. Choose RAW for multiple analyses.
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
