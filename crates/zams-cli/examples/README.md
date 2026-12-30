# Zams circuit examples

Run these commands from this directory with `zams` on your path. The first three circuits use built-in analog devices. The SAR uses Xezim (`zams-xezim`) or Icarus Verilog (`iverilog` and `vvp`). Pass `--no-clobber` if you want Zams to refuse replacing an existing recording path.

See [Spectre and HSPICE decks](commercial.md) for multi-analysis runs and bisection.

## Operating margins and capacitance

```sh
zams op margins.sp --info oppoint --headroom-min 0.25 --top-k 1
zams op margins.sp --info captab
```

Both commands emit `zams.info/1` JSON. In [this sweep](margins.sp) the worst margin for `xamp.m1` is 0.2 V at point 1, where the gate voltage is 1.2 V. The first command flags it as below the requested minimum. Missing margins rank first and have a reason in `status`. The `cutoff` list and worst devices per hierarchy prefix cover the full sweep even when you limit the ranking. For bipolar devices the margin is the reverse bias of the intrinsic base-collector junction.

For conducting NJF and PJF devices, headroom is `|Vds| - (Vgs - VTO)` with gate drive measured from the active source and normalized for polarity. A negative margin indicates linear operation. When `RD` or `RS` creates private terminals, the row reports unavailable intrinsic voltages in `status` and leaves the margin null.

For built-in BJTs and MOS1, `oppoint.ft` estimates unity current gain from intrinsic transconductance and input capacitance at the solved bias. VBIC uses its junction-based estimate. The reported capacitance matrix and MOS1 LUT still refer to the external pins, so series resistors can make the LUT ratio differ from `oppoint.ft`. Use an AC current-gain sweep for the actual unity crossing.

Read `caps.c` in row-major `caps.pins` order, including tied pins. The charge law gives signed ∂Qi/∂Vj in farads. MOS transfer capacitances use the opposite sign. Here `cgd_F` is zero and `cdg_F` is 3.2 fF. Meyer entries describe the simulated reciprocal rate law. `Schur1` denotes first-order elimination of internal variables with temperature held fixed.

In `pairs`, `total` is `-device_ij + fixed_C + pex_Cc + pex_Cg`. Use `total_ji` for the other direction. With `--parasitics FILE`, pairs rank by absolute change from the schematic. The change includes the device bias shift, extracted coupling and extracted ground capacitance (`ground`, also called `pex_Cg`). Use the full extraction for `captab` and omit `--preset mx` and `--rc-fmax`.

For exact transient samples, use a named Spectre info card and pass `--info-out samples.json` to `zams sim`. For example, replace the transient card in a Spectre deck with these two lines.

```text
tr tran step=1n stop=4n infotimes=[0 1n 1.675321n 4n] infoname=sample
sample info what=oppoint where=rawfile
```

The inspector solves each requested time in a separate worker. Use one info card per report. Positive sample times require models independent of absolute time.

## RF mixer sidebands

Run `zams hb --netlist rf_mixer.sp --probe 'v(out)' --pac 100k` with the [HB interface](../../../docs/rf.md#rf).

A 1 MHz local oscillator multiplies a unit 100 kHz probe. The two first-order sidebands appear at signed frequencies of −900 kHz and 1.1 MHz, each with a magnitude of 0.5 V/V.

## LAPLACE low-pass filter

```sh
zams ac --netlist laplace_filter.sp --probe 'v(out)'
```

The filter implements a single pole with a 1 µs time constant. The gain falls from nearly unity at 1 kHz to 0.157 V/V at 1 MHz.

## Coupled transmission line and recovered eye

```sh
zams sim --netlist mtline_crosstalk.sp --probe 'v(rx),v(victim)' --wave-out link.zwf
zams wave soa link.zwf --probe 'v(victim)' --limit 0.1
zams wave eye link.zwf --probe 'v(rx)' --ui 1e-9 --cdr pll
```

Alternating bits travel down one conductor of a 10 cm lossless pair. At the far end, the quiet conductor sees about 75 mV of peak crosstalk. The PLL recovers the driven conductor’s 1 ns bit interval and measures an eye height near 0.5 V.

## Three-bit SAR co-simulation

```sh
zams cosim --netlist sar_cosim.sp --sv sar_cosim.sv --top sar --connect sar_cosim.json
```

The SystemVerilog controller tries one DAC bit at a time and reads the analog comparator after each trial. A 0.68 V input on a 1 V reference gives `SAR code 101`. The command also writes `cosim.xwf2` and `cosim.events`.

## Sweeps, measurements and model setup

| Example | Command | What to look for |
| --- | --- | --- |
| [DC list sweep](../../../docs/sweeps.md#dc-list-sweeps) | `zams dc --netlist divider.sp --probe 'v(out)'` | Five rows with two consecutive visits to 2 V. |
| [Transient measurements](../../../docs/sweeps.md#find-when-and-deriv-measurements) | `zams sim --netlist divider.sp --json-out -` | The last 250 mV crossing occurs at 3.5 ns. |
| [ngspice comparison](../../../docs/sweeps.md#transient-verification-with-ngspice) | `zams sim --netlist divider.sp --probe 'v(out)' --verify-ngspice` | Each sample agrees with ngspice within tolerance. Requires ngspice. |
| [Hierarchical SPEF](../../../docs/netlists.md#ieee-1481-spef-hierarchical-pins) | `zams dc --netlist route.sp --parasitics route.spef --probe 'i(vsrc)'` | The extra 1 kΩ in series reduces the current magnitude to 0.5 mA. |
| [Spectre statistics](../../../docs/sweeps.md#spectre-monte-carlo) | `zams mc --analysis dc --netlist divider.scs --probe 'v(out)' --runs 8 --seed 42` | The midpoint varies around 0.5 V. Try `--variation process` to hold it fixed. |
| [Verilog-AMS connectrules](../../../docs/cosim.md#verilog-ams-connectrules-and-cycle-checks) | `zams pdk compile pad.vams --top top` | The manifest lists one logic-to-electrical boundary. Requires OpenVAF. |

## Workflow guides

- [Multi-test studies and waveform exchange](study.md)

- [SPICE and Spectre front-end guide](../../../docs/netlists.md)
- [Co-simulation guide](../../../docs/cosim.md)

## Cell characterization

See [Liberty and IBIS](characterization.md) for the TOML specs and SPICE wrapper pins.
