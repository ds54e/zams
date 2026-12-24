<!-- SPDX-FileCopyrightText: zams contributors -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# CACE signoff templates

## Run the ideal OTA offline

Start at the repository root with `zams` on `PATH`. The [bench](ota_tb.spice)
uses an ideal transconductor, a single output pole and a fixed bias current.
It needs no PDK or CACE installation.

```sh
tools=$(mktemp -d)
ln -s "$(command -v zams)" "$tools/zams-ngspice"
export PATH="$tools:$PATH"
deck="$PWD/integrations/cace/ota_tb.spice"
work=$(mktemp -d)
mkdir "$work/tran" "$work/dc" "$work/ac"
(cd "$work/tran" && zams-ngspice -b "$deck")
(cd "$work/dc" && zams dc --netlist "$deck")
(cd "$work/ac" && zams ac --netlist "$deck" > sweep.csv 2> measures.log)
cat "$work/ac/measures.log"
```

The link selects Zams batch mode for the transient step.
Run DC and AC separately. Each run writes `ota.dat`
in its working directory. Keep a separate directory per analysis and corner.
The bench sets `wr_singlescale` and `numdgt=17` for deterministic, headerless
`wrdata` tables. Leave probe and waveform overrides off.

| Run | Columns in order | Expected result |
| --- | --- | --- |
| Transient | time (s), Vout (V), I(Vdd) (A) | About 0.1 V after 60 µs |
| DC operating point | Vdd (V), Vout (V), I(Vdd) (A) | −50 µA through Vdd |
| AC | frequency (Hz), real and imaginary Vout, real and imaginary I(Vdd) | About 60 dB, 90° and 15.9 MHz |

## Use the datasheets in a project

Copy either [datasheet](https://cace.readthedocs.io/en/latest/reference/datasheet_format.html)
into your project's `cace/` directory. Set the cell name, paths and limits.
Supply the corresponding schematic in `cace/templates/` with your DUT and PDK
models. The limits are examples. The YAML selects CACE's ngspice tool.
Run, for example, `cace cace/sky130_ota_cace.yaml --source schematic` from the
project root. To cross-check a generated deck, replay its supported analyses
with Zams and compare one ASCII row per condition in `variables` order.

- [SKY130 OTA](sky130_ota_cace.yaml) uses `ota_tb.sch`. Select the model
  section with `CACE{corner}` for TT, SS and FF. Use `CACE{vdd}` and
  `CACE{temperature}` for bias and temperature. Take `dc_gain`, `phase_margin`
  and `gbw` from the AC measurements and negate the last DC column for
  `quiescent_current` in amperes.
- [IHP SG13G2 bandgap](ihp_sg13g2_bandgap_cace.yaml) uses `bandgap_tb.sch`.
  Use the [sweep bounds](https://cace.readthedocs.io/en/latest/reference/template_format.html)
  such as `CACE{temperature|minimum}` inside the bench. At 3.3 V, compute
  tempco as `1e6 * (max(Vref) - min(Vref)) / (Vref_at_25C * 165)` in ppm/°C
  over −40 to 125 °C. At 25 °C, divide the Vref span by the 3.0 to 3.6 V
  supply span for line regulation in V/V.

For the offline OTA, assemble that row from the measurement log and DC table.

```sh
awk 'NR == FNR { if ($2 == "=") m[$1] = $3; next }
     NF == 3 && ("dc_gain" in m) && ("phase_margin" in m) && ("gbw" in m) {
       printf "%s %s %s %.17g\n", m["dc_gain"], m["phase_margin"], m["gbw"], -$3
       ok = 1
     }
     END { exit !ok }' "$work/ac/measures.log" "$work/dc/ota.dat"
```
