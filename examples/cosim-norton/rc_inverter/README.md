# RC inverter with a Norton output

Put `zams` and a SystemVerilog simulator on your PATH. Use Xezim (0.11.8
or later) or Icarus Verilog (`iverilog` and `vvp`). Run this command from
the `rc_inverter` directory.

```sh
zams cosim plant.sp ctrl.sv --top rc_inverter --connect map.json --wave-grid uniform --fst-out cosim.fst
```

Open `cosim.fst` in GTKWave or Surfer and plot `v(vin)` and `v(out)`.
The command also writes the sampled waveform to `cosim.xwf2` and the
boundary transitions to `cosim.events`.

The input starts released. With `"rz": "inf"`, the logic driver draws no
current in this state, so Rin pulls `vin` to the 1 V supply `vdd`. The
receiver reports a high input to the controller, which enables a 100 Ω
pull-down on the `norton_net` output. Together with the 1 kΩ pull-up,
this sets the low output to about 91 mV.

At 10 ps the controller pulls `vin` low. The pull-down on `out` switches
off and the 5 fF capacitor charges through the 1 kΩ pull-up with a 5 ps
time constant. At 40 ps the controller releases `vin` again. Look for
`out` to fall from nearly 1 V back to 91 mV.

## Four-bit SAR ADC

From [the SAR example directory](../sar_adc/), run the same command
with `--top sar_adc`.

```sh
zams cosim plant.sp ctrl.sv --top sar_adc --connect map.json --wave-grid uniform --fst-out cosim.fst
```

Four weighted current sources drive a single `norton_net`. Every 10 ps
the controller keeps or clears one bit based on the comparison of `vin`
and `dac`. For the 0.65625 V input, `v(dac)` approaches 0.5, 0.75, 0.625
and 0.6875 V in turn, then settles at 0.625 V. The controller prints
`SAR code 1010`.
