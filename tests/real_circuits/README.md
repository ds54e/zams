# Real-Circuit Open-PDK Corpus I

Each manifest ID names a directory containing a standalone `circuit.sp`.
The Zams contributors wrote these Apache-2.0 benches for the named process
families. They contain no foundry files or third-party tapeout netlists.
The bounds are regression limits derived from simulation.

## Running a deck

From the repository root, use the manifest's `probes` field and analysis.
For an OTA, use DC without a source sweep for the operating-point voltage,
then run AC. The DC command needs a raw destination for multiple probes.

```sh
cd tests/real_circuits
zams dc --netlist sky130_ota/circuit.sp --probe 'v(out)'
zams ac --netlist sky130_ota/circuit.sp --probe 'v(out)'
zams dc --netlist sg13g2_gmid/circuit.sp --probe 'i(vn),i(vp)' --raw-out sweep.raw
zams sim --netlist pex_hold/circuit.sp --probe 'v(hold),v(out)'
```

The default runs use local MOS1 cards, junctions, controlled sources and
passives. The bandgap runs one DC solution per temperature from −40 to
125 °C. OTA gain uses the 1 kHz point with a 1 V AC input. Phase margin is
180° plus phase at the first falling unity-gain crossing. Oscillator frequency
uses the last two complete periods. Buffer delays use 50% crossings. DAC
settling starts at the final code change and requires every subsequent
sample to remain within 0.1% of 1.6875 V. The hold bench measures kickback
across comparator evaluation, after the sampling clock has fallen.

## Regression and external models

Run from the repository root.

```sh
cargo test --offline --locked -p zams-cli --test v014_real_corpus
ZAMS_REQUIRE_PDK_BUNDLES=1 cargo test --offline --locked -p zams-cli --test v014_real_corpus
```

Both commands compare all native CSV samples at one and four threads.
The second requires trusted models under `$ZAMS_TIER3_DIR/pdks`
(default `~/zams-tier3/pdks`) and libraries under `$ZAMS_OSDI_DIR/osdi`
(default `third_party/osdi/osdi`). It uses the bundle's
`local/bin/ngspice` or `ngspice` on PATH and requires version 47.

* SKY130 uses the 1.8 V TT wrappers. GF180MCU uses the typical 3.3 V
  section. Zams loads `bsim4_ecl.osdi` for both. SG13G2 uses the LV
  MOS TT section and `psp103.osdi`. The harness substitutes only the MOS
  models and adds solver tolerances in a temporary copy.
* OpenRule1um uses the illustrative BSIM3v3 cards from the repository's
  xschem inverter example. Set `use_bsim3=1` in a copy to select LEVEL=8.
  Live mode compares MOS1 in both tools and always exercises LEVEL=8 in
  ngspice. With a trusted `osdi/bsim3v3.osdi`, it also compares LEVEL=8
  directly in Zams. The standard bundle lacks that descriptor.
* The three Tiny Tapeout-style benches model post-layout parasitics
  locally. They require no additional process files.

Each metric has inclusive lower and upper limits. `pdk_metrics` replaces
`metrics` when the compact model needs different bounds. Live comparisons
allow 2 mV for voltages, 1% for currents, timing and ratios, 0.1 dB for
gain and 1° for phase. Free-running oscillators use each solver's own
crossing times to avoid accumulating phase error across adaptive grids.

## RC-tree extraction

The buffer uses this illustrative routing plan (lengths in µm).

```text
                            stub
                             |
                            115
                             |
    inverter 1 -- via ----- fork ------- 75 -------- gate of inverter 2
                                   <--- 50 --->
                        out ----------- 80 --------- drain of inverter 2
```

The first inverter drives a 15 Ω via stack at the fork. A 75 µm main run connects
the fork to the second gate. The other branch runs 115 µm to a spare
receiver. The second inverter drives an 80 µm run alongside the main
run for 50 µm. The assumed width is 0.20 µm and sheet resistance is
0.20 Ω per square, giving 75, 115 and 80 Ω. Ground capacitance is
0.20 fF/µm, lumped downstream with 5, 12 and 84 fF of receiver load.
The parallel run contributes 10 fF mutual capacitance at 0.20 fF/µm.
Local diffusion and fork loads are separate. The DAC and hold benches
use estimated lumped capacitances as documented in the manifest.
