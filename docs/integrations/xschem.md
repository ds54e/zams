# Run Zams from Xschem

The **Zams batch** simulator runs a SPICE netlist and writes a SPICE3
`.raw` file for Xschem. You can switch back to ngspice in the same project.

> On Windows, **WSL2 Ubuntu 24.04** is recommended for Xschem + bundled `zams-xezim` (matching open-PDK workshops and `IIC-OSIC-TOOLS`).<br>
> Native Windows runs `zams.exe` + `zams-celox-cosim.exe` + user-installed Icarus Verilog (optional).

## Try a transient without a PDK

Start in the Zams checkout with `zams` on `PATH`. In `IIC-OSIC-TOOLS`, use
a shell inside the container where Xschem runs. Start Xschem from that
shell so it inherits the same paths.

```sh
export PATH="$PWD/integrations/xschem:$PATH"
zams-ngspice --version
zams-ngspice -b examples/xschem/transient.spice
```

Open `transient.raw` in the simulation working directory. In this
[RC filter](../../examples/xschem/transient.spice), `v(in)` pulses from 0 to
1 V and `v(out)` should reach about **0.63 V at 1 µs**.

The [launcher](../../integrations/xschem/zams-ngspice) translates `-b FILE`
to `zams sim --netlist FILE` and sets `ZAMS_NGSPICE_COMPAT=1` for that run.
It looks for `zams` on `PATH`, then beside the launcher. Set `ZAMS_BIN` to an
absolute executable path to override both. Redirect logs with
`>run.log 2>&1`. The launcher rejects `-o` and `--out` because they have
different meanings in ngspice and Zams.

## Register Zams batch

Append this line to your existing `xschemrc` after the usual PDK setup.
Replace `/path/to/zams` with the checkout path visible to Xschem.

```tcl
source {/path/to/zams/integrations/xschem/xschem.tcl}
```

Restart Xschem, open **Simulation and Waves** and select **Zams batch**.
The [Tcl hook](../../integrations/xschem/xschem.tcl) registers
`[list zams-ngspice -b $N]` and leaves the default simulator unchanged.
Xschem substitutes the netlist filename for `$N` at run time. Tcl keeps
paths with spaces together as one argument.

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
An [installed archive](../pdk_qualification.md#installed-models) is visible
to Xschem under the same data home without setting `ZAMS_OSDI_DIR`.
For a local OSDI library, put a line such as `pre_osdi "/path/to/bsim4_ecl.osdi"` in the
deck or pass `--osdi FILE` directly to Zams. Load only trusted libraries.

| Process | Model and checks |
| --- | --- |
| SKY130 | Use `bsim4_ecl.osdi` for BSIM4. Check the gate capacitances before calculating `fT` below. |
| IHP SG13G2 | Use `psp103.osdi` for PSP103 (`PSP103VA`). Keep channel current `ids` distinct from terminal current `ide`. |
| ISHI-kai OpenRule1um | NMOS and PMOS cards with `LEVEL=8` select BSIM3v3. Supply `bsim3v3.osdi`. |

Try the [OpenRule1um-style inverter](../../examples/xschem/openrule1um_bsim3v3_inv.spice)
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
Only saved vectors can populate labels. If the plot contains just node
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
