# Zams circuit examples

Run these commands from this directory with `zams` on your path. The first five circuits use built-in analog devices. The SAR also uses Icarus Verilog (`iverilog` and `vvp`). Choose fresh recording paths when repeating the waveform and co-simulation examples.

## RC ring stability

```sh
zams floquet --netlist floquet_rc.sp --period 1n --seam x3,x0 --cells 4
```

The four-tile cell repeats four times around the ring. All 16 modes decay. The slowest has a multiplier of about 0.368 over one nanosecond.

## RF mixer sidebands

```sh
zams hb --netlist rf_mixer.sp --probe 'v(out)' --pac 100k
```

A 1 MHz local oscillator multiplies a unit 100 kHz probe. The two first-order sidebands appear at signed frequencies of −900 kHz and 1.1 MHz, each with a magnitude of 0.5 V/V.

## LAPLACE low-pass filter

```sh
zams ac --netlist laplace_filter.sp --probe 'v(out)'
```

The filter implements a single pole with a 1 µs time constant. The gain falls from nearly unity at 1 kHz to 0.157 V/V at 1 MHz.

## Coupled transmission line and recovered eye

```sh
zams sim --netlist mtline_crosstalk.sp --probe 'v(rx),v(victim)' --wave-out link.xwf2
zams wave soa link.xwf2 --probe 'v(victim)' --limit 0.1
zams wave eye link.xwf2 --probe 'v(rx)' --ui 1e-9 --cdr pll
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
| [DC list sweep](spice-front.md#dc-list-sweeps) | `zams dc --netlist divider.sp --probe 'v(out)'` | Five rows with two consecutive visits to 2 V. |
| [Transient measurements](spice-front.md#find-when-and-deriv-measurements) | `zams sim --netlist divider.sp --json-out -` | The last 250 mV crossing occurs at 3.5 ns. |
| [ngspice comparison](spice-front.md#transient-verification-with-ngspice) | `zams sim --netlist divider.sp --probe 'v(out)' --verify-ngspice` | Each sample agrees with ngspice within tolerance. Requires ngspice. |
| [Hierarchical SPEF](spice-front.md#ieee-1481-spef-hierarchical-pins) | `zams dc --netlist route.sp --parasitics route.spef --probe 'i(vsrc)'` | The extra 1 kΩ in series reduces the current magnitude to 0.5 mA. |
| [Spectre statistics](spice-front.md#spectre-monte-carlo) | `zams mc --analysis dc --netlist divider.scs --probe 'v(out)' --runs 8 --seed 42` | The midpoint varies around 0.5 V. Try `--variation process` to hold it fixed. |
| [Verilog-AMS connectrules](cosim.md#verilog-ams-connectrules-and-cycle-checks) | `zams compile pad.vams --top top` | The manifest lists one logic-to-electrical boundary. Requires OpenVAF. |

## Workflow guides

- [SPICE and Spectre front-end guide](spice-front.md)
- [Co-simulation guide](cosim.md)
- [Floquet and shooting guide](floquet.md)
- [Forall corner-verification guide](forall.md)
- [Multiverse exploration guide](multiverse.md)
- [Rerun differential replay guide](rerun.md)
- [Rescue convergence recovery guide](rescue.md)
- [Differential beta (`dbeta`) guide](dbeta.md)
