<!-- SPDX-FileCopyrightText: zams contributors -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# Run Zams from Xschem

From the repository root, add the launcher to the environment that starts
Xschem. In IIC-OSIC-TOOLS, run these commands inside the container.

```sh
export PATH="$PWD/integrations/xschem:$PATH"
zams-ngspice --version
zams-ngspice -b examples/xschem/transient.spice
```

The launcher uses `ZAMS_BIN` if set, then looks for `zams` on `PATH`, then
beside the launcher. Set `ZAMS_BIN` to an absolute executable path to choose
a specific build. The system `ngspice` stays available.

Append the line in [xschemrc.example](xschemrc.example) to your existing
`xschemrc`, adjusting the path to the [Tcl hook](../../integrations/xschem/xschem.tcl).
Restart Xschem and select **Zams batch** in **Simulation and Waves**.
The hook leaves the current simulator selected until you change it.

The launcher maps `-b FILE` to `zams sim --netlist FILE` and sets
`ZAMS_NGSPICE_COMPAT=1` for the child process. Include a `.tran` card and
a `.control` block with `run` and `write`, as in [transient.spice](transient.spice).
Open `transient.raw` in the simulation working directory to compare the input
pulse with the capacitor voltage. The same deck runs with `zams sim --netlist
examples/xschem/transient.spice` or `ngspice -b examples/xschem/transient.spice`.
Use shell redirection for logs. The launcher rejects `-o` and `--out` because
ngspice and Zams use them for different output types.

## ISHI-kai OpenRule1um-style inverter

The [inverter](openrule1um_bsim3v3_inv.spice) uses illustrative BSIM3v3
`LEVEL=8` cards and contains no PDK data. Run it with ngspice or supply a
trusted BSIM3v3 OSDI library to Zams. The DC sweep varies the input offset
from 0 to 3.3 V. The transient output falls when the input pulse rises.

```sh
deck=examples/xschem/openrule1um_bsim3v3_inv.spice
ngspice -b "$deck"
model=/path/to/bsim3v3.osdi
zams op --netlist "$deck" --osdi "$model"
zams dc --netlist "$deck" --osdi "$model" --probe 'v(out)'
zams sim --netlist "$deck" --osdi "$model"
```

If a schematic emits `.option savecurrent`, use `.option savecurrents` in
Zams for named branch currents, or request `i(Vdd)` explicitly as in the deck.

For MOS3 (`LEVEL=3`), select ngspice. Zams stops with
`unknown OSDI model nmos` or `unknown OSDI model pmos` for these cards.
