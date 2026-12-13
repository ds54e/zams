# SAR rescue

From the workspace root, run the settling-limited four-bit DAC example with
ngspice-47, iverilog and vvp installed.

```sh
cargo run --offline --release -p zams-cli --bin zams -- rescue --demo --out-rtl rescue.sv > rescue.json
```

The first trial starts at settled midscale. Each subsequent trial changes the
binary-weighted DAC over 1% of a clock tick. The positive comparator pin retains
the trial bit. The only intervention is to hold the trial for one extra tick
before sampling. It is available once per bit in the last one to three decisions.

A depth-three observation tree has seven action bits. Bit zero controls the
first decision in the window. After comparator observation `b`, the next node
is `2 * node + 1 + b`. A set policy bit requests a wait. For every training
input the search forks the transient at each available action and compares its
code and per-bit waits with fresh, time-zero conversions for all 128 policies.
The report gives the maximum error in LSBs and maximum ticks for each policy in
numeric order. The fastest feasible policy wins, with ties broken by policy word.

Rescue supports only the Icarus digital backend. Icarus runs the generated
module one clock edge at a time. Its trial code and sample enable determine
the DAC waveform and readout time. At each sample, ngspice-47 runs the entire
applied waveform from DC and returns a comparator bit to Icarus.

For both the baseline and the selected policy, rescue compares the replayed
code and per-bit waits against an internal cold-start reference. The demo
checks all 16 search voltages and 200 additional input voltages.
The accuracy and latency bounds apply to those inputs on the supplied plant.

The emitted module has a synchronous active-high reset. Drive the DAC from
`trial_code`, present the comparator bit on `cmp`, and read `code` when `done`
goes high. Assert reset for another conversion. The simulation testbench is
separate from the synthesizable controller.

For a custom transient plant, leave `vin` and `dac` available for external
drive and supply trial input voltages. The DAC has 1 kΩ output resistance.
For example, the command below finds a history-dependent one-tick rescue on
two inputs of the same plant.

```sh
cargo run --offline --release -p zams-cli --bin zams -- rescue \
  --netlist crates/zams-cli/examples/rescue_rc.sp \
  --inputs 0.190625,0.621875 --vdiff vin,settled --out-rtl rescue.sv
```
