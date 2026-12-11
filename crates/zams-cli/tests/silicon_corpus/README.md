# Open-PDK silicon parity corpus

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
