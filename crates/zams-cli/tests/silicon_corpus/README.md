# Open-PDK silicon parity corpus

## 60 circuits with unmodified foundry devices

Run the inventory and live gate from the repository root with a trusted
`ZAMS_OSDI_DIR` bundle (default `third_party/osdi`).

```sh
cargo test --offline -p zams-cli --test pdk_certification foundry:: -- --nocapture
```

[foundry.sp.in](foundry.sp.in) contains 30 circuit bodies separated by blank
lines. [foundry.rs](foundry.rs) instantiates each body twice at TT and 27 °C.
Only the testbench supplies the dimensions, stimulus and analysis. Both engines
read the same foundry subcircuits and model cards from `pdk_models`.

| Process | Supply | Library and devices | Zams module |
| --- | --- | --- | --- |
| SG13G2 | 1.2 V | `cornerMOSlv.lib` section `mos_tt`, `sg13_lv_nmos` and `sg13_lv_pmos` | `psp103.osdi` |
| SKY130 | 1.8 V | `nfet_01v8` and `pfet_01v8` TT includes with 0.3 µm diffusion lengths | `bsim4_ecl.osdi` |

The certification harness checks the OSDI manifest. It builds Berkeley BSIM4
from the pinned offline inputs in scratch space when the bundle lacks ECL.
The temporary SKY130 index selects the two shipped cell families from the
foundry index and includes the original files. No model or library is copied
into the repository. Without the default bundle only the inventory runs.
An explicitly selected bundle must be usable.

| Analysis | Cases per kit | Coverage |
| --- | ---: | --- |
| DC | 10 | Inverter, four mirrors, follower, diode load, comparator, bandgap and LDO |
| AC | 6 | Two OTAs, common source, cascode, shunt feedback and tuned LNA |
| Noise | 4 | Degenerated, common gate, differential and active load stages |
| Transient | 10 | Buffer, NAND, NOR, sample and hold, transmission gate, mux, tristate, current-starved inverter, differential switch and three-stage ring |

The bandgap uses a PMOS mirror, forward-biased diffusion junctions at a 4:1
current density ratio and an ideal summing amplifier. The LDO uses a differential
error stage and a PMOS pass device. The ring receives one startup kick and must
produce at least two rising edges after the kick ends.

At least 57 of 60 circuits must converge. The harness checks finite values on
every grid point and requires identical round-trippable output at 1 and 20
threads (0 ULP). Only solver nonconvergence can count against the three-case
allowance. AC and noise use five points from 1 MHz through 10 GHz.

When ngspice-47 is available in the bundle or on PATH, the harness compares
`v(out)` at all nine points per DC sweep and all 200 print times per transient
(5 ps through 1 ns). The absolute limit is 2 mV with no relative allowance.
ngspice uses PSP103 through OSDI and its native BSIM4 implementation for SKY130.

## Earlier SG13G2 transient regressions with flattened cards

The 30 named transient tests exercise six IP families with five circuit topologies each. The family files define the SPICE subcircuits. Each test instantiates one DUT with the same 1.2 V supply, input ramp and 10 fF output load. Two-input logic gates use a second, staggered stimulus to visit all four input combinations.

| Family | Circuits |
| --- | --- |
| CMOS buffers | Inverter, two-stage buffer, tapered buffer, current-starved inverter, tristate driver |
| Combinational logic | NAND2, NOR2, AND2, OR2, XOR2 |
| Analog switches | NMOS pass, PMOS pass, transmission gate, sample-and-hold, transmission-gate mux |
| Common-source amplifiers | Resistive load, source degeneration, diode load, active load, cascode |
| Differential pairs | Resistive tail, current-source tail, mirror load, source degeneration, PMOS input |
| Current mirrors | NMOS sink, PMOS source, scaled sink, Widlar, cascoded sink |

Tier 1 runs offline with the workspace tests. It flattens all 30 decks, checks the inventory and output devices, and exercises waveform interpolation and rejection of malformed, incomplete or flat output.

Tier 2 uses the IHP SG13G2 low-voltage PSP103 devices at the typical process corner and 27 °C. The bundle must contain `local/bin/ngspice` (version 47), `osdi/psp103.osdi` and `decks/ihp_sg13g2_lv_flat.mod`. The default location is `third_party/osdi` under the repository root. Set `ZAMS_OSDI_DIR` to select another bundle.

```sh
cargo test --offline -p zams-cli --test silicon_corpus -- --ignored
```

To run one circuit, add its Rust test name before `--`, for example `logic::xor2`. The CLI runs both engines on the same circuit and compares `v(out)` against the linearly interpolated ngspice trace at every 5 ps print time through 1 ns. Every sample must agree within 2 mV absolute, with zero relative allowance. The harness also requires all 200 finite samples and at least 50 mV of output swing.
