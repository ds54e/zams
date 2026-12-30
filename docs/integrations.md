# Xschem and waveform integrations

## Do this first

1. Put `zams` on PATH and run `ln -s "$(command -v zams)" "$HOME/.local/bin/zams-ngspice"` with `~/.local/bin` on PATH. Start Xschem from this shell.
2. Add `source {/path/to/zams/integrations/xschem/xschem.tcl}` after PDK setup in `xschemrc`, replacing the path. Restart Xschem.
3. Select **Simulation and Waves → Zams batch**. The menu runs `zams-ngspice -b` on the generated netlist.
4. Test without a PDK using `zams-ngspice -b examples/xschem/transient.spice`. Open `transient.raw` in the working directory and plot `v(out)`. Expect about 0.63 V at 1 µs.
5. For transistor labels, use a separate `.op` deck without a DC sweep. Run `zams dc --netlist bias.spice --raw-out bias.raw`, load the plot and select **Annotate OP**. Check `@m1[gm]` in the variable list.

## IIC-OSIC-TOOLS

Run inside the container where Xschem can see the checkout and model files. Use the same PATH and data home for both GUI and shell. On Windows use WSL2 Ubuntu 24.04 for this workflow.

A copy or link whose filename contains `ngspice` (case insensitive) enables
batch compatibility. Use `zams-ngspice -b -r out.raw -o run.log deck.sp`.
Omit the deck or use `-` to read stdin. Use `-o /dev/null` (Windows `-o NUL`)
to discard logs. The RAW path accepts any extension. Without `-r`, use a deck `write` command
to save a waveform. Xschem's `-i FILE -a` runs in batch mode. Native
`zams deck.sp -o out.raw` continues to write a waveform.

### Use the stock ngspice command

For projects that call `ngspice` by name, limit the PATH change to Xschem
or CACE so verification can still find the reference simulator.

```sh
tools=$(mktemp -d)
ln -s "$(command -v zams)" "$tools/ngspice"
PATH="$tools:$PATH" xschem
```

Xschem reads SPICE RAW. For Surfer, export a transient in FST format with
`zams -b -o x.fst circuit.sp` directly.

## Generate RAW plots

Netlist and simulate your schematic. For a transient, include a `.tran`
card and a control block like this one. Adapt the node names and output
filename to your schematic.

```spice
.tran 20n 10u
.control
  run
  write transient.raw v(in) v(out)
  quit
.endc
```

## Choose signals and inspect failed measurements

Use `.save all` with `.option savecurrents` to keep node voltages and add
branch currents such as `i(v1)`. With `.save v(out)`, the same option adds
currents while keeping the voltage selection limited to `v(out)`.
For MOS1, BSIM and PSP devices, look for `i(@m1[id])`, `i(@m1[ig])`,
`i(@m1[is])` and `i(@m1[ib])`. Hierarchical MOS names include the leaf
prefix, for example `i(@m.x1.xm1.msky130_fd_pr__nfet_01v8[id])`.
An explicit save of the same current adds only one column.

Built-in BSIM4 reports signed currents into the four external pins in
operating-point and DC sweep output. This includes any access resistances.

Spectre `options currents=all` includes the same four MOS1 terminal currents in operating-point and DC sweep output. Use `save M1:d` or `save M1:1` to select the drain. Transient device saves include only the instantaneous drain current because the other terminal currents require charge history.

A shared Xschem `.save` file can also request device outputs such as
`@m1[gm]` in transient and AC plots. AC includes the DC operating point
with zero imaginary part. Use `zams sim --netlist circuit.sp --raw-out x.raw`
to evaluate device outputs at each transient print time, including private
model voltages. These are instantaneous operating-point values. They exclude
displacement currents and the time-step-dependent conductances that ngspice
adds to VBIC `gpi` and `gmu` in transient analysis.

For transient plots, batch mode (including the Xschem launcher) and `sim`
without a dedicated RAW stream (including simultaneous `--wave-out`) save
branch currents only for `.option savecurrents`. They reject explicit device
saves that require the full solution. Use `.save ac @m1[gm]` to limit a save
to AC in a mixed deck. With `--verify-ngspice`, Zams compares public node
voltages and branch currents and uses them to compute RAW device outputs.
If the solution includes private nodes that public probes cannot cover,
verification omits implicit MOS currents with a warning and rejects explicit
device outputs that need those nodes.

MOS1 reports polarity-normalized terminal currents and `vgs`, `vds` and
`vbs` as in ngspice. Its signed `vth` and `vdsat` include temperature and
body bias.

PSP103 uses the same polarity convention for saved `id` and `is`. These
follow the drain and source pins in the netlist. Direct requests for `ide`
and `ise` return the model's active drain and source values. When `sdint`
is negative, the model has interchanged those terminals.

For SPICE level 1 cards, the CLI uses Meyer differential gate capacitances
when the model specifies `tox`. Saved `@m1[cgg]` and the `CGG` column of
`dc --gm-id -o` use the same gate capacitance as AC at the solved bias,
including overlaps. The explicit `cox` extension retains the Ward–Dutton
charge model. Rust callers can select the CLI behavior by setting
`SpiceDeck::meyer_mos1` before building the circuit. The CLI warns about
`wd` and uses the drawn width. The `ld` correction still applies to the
channel length.

For flicker noise, an explicit `nlev` selects the noise law. Meyer cards
default to `nlev=2`, which applies `af` to frequency. Other MOS1 cards
default to `nlev=0`, which applies `af` to channel current.

With `.tran ... uic`, the first backward Euler step uses the average of
the Meyer capacitances at the declared and solved biases. This accounts
for charge transferred by ideal voltage sources at startup. When both
`cgdo` and `cgso` are zero, transient analysis uses a numerical drain-source
capacitance to keep the drain solvable at pinch-off. It is 50 parts per
million of the total oxide capacitance when the drain has no linear path,
linear storage or MOS1 gate load. Other drains use one part per million.
AC uses the original partition.

The Zams extension `@m1[region]` uses **0** for cutoff, **1** for linear,
**2** for saturation and **3** for subthreshold. Below threshold, positive
polarity-normalized gate drive selects subthreshold. Above threshold,
the model’s saturation voltage separates linear and saturated operation.

An unresolved `.meas` leaves the waveform available. For
example, run `zams -b circuit.sp --json >results.json` directly to save the
default RAW file and a JSON report. Check the exit status and diagnostics.
A missing measurement is `null` in JSON and causes a nonzero exit after
output is written. A mixed deck can include `.op`, `.tf`, `.sens`, `.tran`
and `.four` in that order. Use RAW for multiple plots. VCD requires
transient data and an AC-only deck is rejected before simulation.

## Find PDK files and load models

Zams expands `$PDK_ROOT` and `$PDK` in `.include` and `.lib` paths.
With `PDK_ROOT` unset, it searches known installation roots including
`/foss/pdks` in `IIC-OSIC-TOOLS`. If several kits match, select one
before launching Xschem. These settings select SKY130A.

```sh
export PDK_ROOT=/foss/pdks
export PDK=sky130A
```

A deck can then select the typical corner with
`.lib "$PDK_ROOT/$PDK/libs.tech/ngspice/sky130.lib.spice" tt`.
Finding the model cards and loading their simulation engine are separate
steps. Run `zams pdk doctor` to check engines and model cards separately.
An [installed archive](pdk.md#installed-models) is visible
to Xschem under the same data home without setting `ZAMS_OSDI_DIR`.
For a local OSDI library, put a line such as `pre_osdi "/path/to/bsim4_ecl.osdi"` in the
deck or pass `--osdi FILE` directly to Zams. Load only trusted libraries.

| Process | Model and checks |
| --- | --- |
| SKY130 | Use `bsim4_ecl.osdi` for BSIM4. Check the gate capacitances before calculating `fT` below. |
| IHP SG13G2 | Use `psp103.osdi` for PSP103 (`PSP103VA`). Keep channel current `ids` distinct from terminal current `ide`. SG13G2 HBTs use `vbic_1p3.osdi` (`vbic13_4t`). |
| ISHI-kai OpenRule1um | NMOS and PMOS cards with `LEVEL=8` select BSIM3v3. Supply `bsim3v3.osdi`. |

Try the [OpenRule1um-style inverter](../examples/xschem/openrule1um_bsim3v3_inv.spice)
with illustrative parameters. It needs the BSIM3v3 engine and includes
no foundry model data.

```sh
zams sim --netlist examples/xschem/openrule1um_bsim3v3_inv.spice \
  --osdi /path/to/bsim3v3.osdi
```

## Annotate the operating point

Generate a separate operating-point plot from a netlist with `.op` and
no `.dc` sweep. For a netlist named `bias.spice`, run the following command.

```sh
zams dc --netlist bias.spice --raw-out bias.raw
```

Load `bias.raw` in Xschem and select **Annotate OP**. Device labels
use `@dev[param]`. For a transistor named `m1`, look for
`@m1[gm]`, `i(@m1[id])` and `v(@m1[vgs])` in the plot's variable list.
Only saved vectors can populate labels. Omit `--probe` for the full native
RAW table. Passing `@m1[gm]` as a DC CLI probe fails. If the plot contains just node
voltages and branch currents, check the device table with
`zams op --netlist bias.spice --instance m1`. Use the flattened device
name for a transistor inside a subcircuit.

For SKY130, use `zams pdk inspect --osdi /path/to/bsim4_ecl.osdi` to check
which operating-point variables the adapter exposes. With ngspice-compatible
capacitances at the same bias, estimate the unity-current-gain frequency
in hertz from the following expression.

```text
fT = @m1[gm] / (2*pi*(@m1[cgg] + @m1[cgdo] + @m1[cgso]))
```

Use the intrinsic gate capacitance plus both overlaps exactly once.
If the adapter reports a total gate capacitance, adding overlaps again
would underestimate `fT`.

## SG13G2 HBT annotation

`zams pdk install sg13g2 --from DIR` also installs a prebuilt
`vbic_1p3.osdi` when the bundle includes it. A separate verified engine
can be installed with `zams pdk install vbic --from DIR`. Supply the
bundle manifest or a matching `.osdi.sha256` file. If the optional VBIC
engine fails validation, the installer warns and keeps PSP103 registered.

For the `npn13G2` symbol in `XQ1`, the menu saves the following fields on
`@q.xq1.qnpn13g2`. RAW wraps the voltages in `v()` and currents in `i()`.

```spice
.save @q.xq1.qnpn13g2[gm] @q.xq1.qnpn13g2[go] @q.xq1.qnpn13g2[gmu]
.save @q.xq1.qnpn13g2[gpi] @q.xq1.qnpn13g2[gx]
.save @q.xq1.qnpn13g2[vbe] @q.xq1.qnpn13g2[vbc]
.save @q.xq1.qnpn13g2[ib] @q.xq1.qnpn13g2[ic]
.save @q.xq1.qnpn13g2[cbe] @q.xq1.qnpn13g2[cbc]
.save @q.xq1.qnpn13g2[cbep] @q.xq1.qnpn13g2[cbcp]
```

The adapter also exposes `ie`, `is`, `vce`, `beta`, `cje`, `cjc` and `ft`.
Here `cje` and `cjc` alias the biased `cbe` and `cbc`. The `ft` estimate
uses the sum of all four capacitances above. The substrate current `is`
flows into the device for terminal current balance, opposite to the ngspice
level 9 reference direction.

## Check for a stale Berkeley engine

Run `zams pdk doctor` with trusted installed engines. It loads the verified
BSIM4 descriptor and lists any missing `ng_*` outputs, including
`ng_cgso` and `ng_cgdo`. To rebuild on Linux, set `ZAMS_OSDI_DIR` to the
offline source bundle containing `osdi.h` and `tarballs/ngspice-47.tar.gz`.
Run these commands from the checkout.

```sh
python3 crates/zams-osdi/pdk/prepare_bsim4_ecl.py "$ZAMS_OSDI_DIR" target/bsim4_ecl.osdi
sha256sum target/bsim4_ecl.osdi | cut -d ' ' -f1 > target/bsim4_ecl.osdi.sha256
zams pdk install bsim4-ecl --from target
```

An explicit `--osdi` or installed archive can take precedence over this
cache entry. Check the selected path with `zams pdk doctor --format json`.

## CACE templates

The [CACE guide](../integrations/cace/README.md) includes a PDK-free ideal OTA. Use separate working directories for transient, DC and AC because each writes `ota.dat`. Run the launcher for transient and `zams dc` and `zams ac` for the other analyses. Expect roughly 60 dB, 90° phase margin and 15.9 MHz from the AC measurements. Negate the final DC supply current for quiescent current.

The [SKY130 OTA](../integrations/cace/sky130_ota_cace.yaml) and [IHP bandgap](../integrations/cace/ihp_sg13g2_bandgap_cace.yaml) templates select CACE's ngspice tool. Supply the matching schematic and PDK, adapt project paths and limits, then replay generated decks with Zams to cross-check rows in datasheet order.

## GTKWave and Surfer

Run `zams rc.sp -o out.fst` on the [standalone RC circuit](netlists.md#standalone-rc-example), then `gtkwave out.fst` or `surfer out.fst`. Use the direct CLI for `-o`. For a [co-simulation](cosim.md), keep both default recordings and merge transitions with voltages.

```sh
zams wave export cosim.xwf2 --format fst --events cosim.events --out out.fst
```

The default scopes are `cosim.analog` and `cosim.digital`. Use `--trace-layout flat` for scalar labels. A multi-run analog recording requires a specific `--run N` for FST.

## C and Python sessions

Use [libzams and pyzams](../tools/zams-capi/README.md) to load SPICE once,
change parameters or temperature, and run OP, DC, transient, AC, S-parameter
and noise analyses in memory. Clone a session with `zams_session_clone` or
use `ZamsSessionPool` for parallel sweeps. Set `verify_cold=True` to compare
each result bit for bit with a fresh parse and solve. The [C99 header](../tools/zams-capi/include/zams.h) defines
handle ownership and status codes. The [Python wrapper](../python/pyzams.py)
returns read-only vector views that remain valid after the session closes.
