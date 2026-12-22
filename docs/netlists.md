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

### Numeric suffixes

SPICE ignores case. Use `meg` for 10⁶, `k` for 10³, `m` or `M` for 10⁻³, `u`, `n`, `p` and `f` for 10⁻⁶ through 10⁻¹⁵. `1mil` equals `25.4u`. Spectre scale factors are case-sensitive. For portable decks prefer exponents.

| Context | Literal | Interpretation |
| --- | --- | --- |
| SPICE device or parameter | `1000a` or `1000A` | Ambiguous and rejected. Use `1e-15` for 1000 atto or `1000amp` for 1000 amperes |
| SPICE current | `1amp` or `1mA` | 1 A or 0.001 A |
| SPICE `.meas` or `.measure` operand | `1E-3A` or `1E-3a` | Both mean 0.001 A |
| Spectre | `1000a` or `1000A` | Lowercase means 1e-15, uppercase means 1000 amperes |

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

`.tran TPRINT TSTOP [TSTART [TMAX]]` usually starts with a DC solve. `.ic V(out)=0` can clamp a node during that solve. Trailing `UIC`, `sim --uic` or Spectre `skipdc=yes` skips it and uses `.ic` and capacitor/inductor `ic=` values, with unassigned storage initially zero. For foundry rings use the [pulse startup recipe](limits.md#transient-ic-and-uic-on-foundry-osdi-mos-circuits).

### Transient verification with ngspice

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

## Incremental AMS

Save `rc.sp` from the [standalone RC example](#standalone-rc-example), then run this twice from that directory.

```sh
zams check --netlist rc.sp --probe 'v(out)' --incremental --cache-dir ./cache \
  --prefix-time 1e-6 --verify-cold --determinism-threads 1,4 --json
```

Pick a cut strictly inside the transient, before any edit. A changed PWL endpoint can alter the slope before the cut. Reuse binds build, solver settings, worker count, topology, model identities, source history through the cut, sweep coordinates, probes and measurements. The cache keeps up to 128 checkpoints. `cache_hit` requires every point and worker count to resume.

`--verify-cold` compares the entire CSV hash against a fresh run with the same cut. Without it, hit speedups use the saved prefix time to estimate cold time. For HDL replay see [coupled boundaries](cosim.md#reuse-a-coupled-boundary).
