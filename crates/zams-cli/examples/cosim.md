# Closed-loop analog and SystemVerilog simulation

Run the three-bit SAR fixture from the repository root. Its SV controller drives a
weighted DAC, samples a comparator with a 2 ps pole and prints `SAR code 101`.

```sh
zams cosim --netlist crates/zams-cli/tests/cosim/sar.cir \
  --sv crates/zams-cli/tests/cosim/sar.sv --top sar \
  --connect crates/zams-cli/tests/cosim/map.json
```

The analog deck can use SPICE or Spectre syntax. Its transient analysis supplies
the stop time in whole picoseconds. The generated SystemVerilog harness
instantiates the module named by `--top` and connects its ordinary named ports.
Give timing-dependent SV source an explicit timescale.

## Pin map

```json
{
  "vdd": "vdd",
  "vss": "0",
  "sample_ps": 1,
  "rhi": 50,
  "rlo": 50,
  "rz": 1000000000,
  "low_ratio": 0.48,
  "high_ratio": 0.52,
  "d2a": [{"port": "trial", "nodes": ["b0", "b1", "b2"]}],
  "a2d": [{"port": "cmp", "node": "cmp"}, {"port": "ready", "node": "vdd"}]
}
```

Each `d2a` entry connects an SV output to analog nodes. Each `a2d` entry
connects analog nodes to an SV input. Use `node` for a scalar or `nodes` for a
packed port, ordered from the least significant bit. Port widths must match.
Use simple SV identifiers and existing electrical nodes. A map can have many
ports in each direction or use a single direction.

| Field | Default | Meaning |
| --- | --- | --- |
| `vdd`, `vss` | `"vdd"`, `"0"` | Live supply nodes shared by the mapped pins |
| `rhi`, `rlo`, `rz` | 50, 50, 1e9 Ω | Pull-up, pull-down and released resistance |
| `low_ratio`, `high_ratio` | 1/3, 2/3 | Falling and rising thresholds as fractions of the live rail span |
| `sample_ps` | 1 | Positive integer period between pipe exchanges, in ps |

A 1 connects the pad to VDD through `rhi`. A 0 connects it to VSS through
`rlo`. X enables both branches at nominal strong strength. Z leaves a leakage
path to VSS through `rz`. The analog DC operating point starts with all drives
released. Receivers use `VSS + ratio * (VDD - VSS)` at each solve. They retain
their last state between thresholds and start at X if the initial voltage is in
that band.

## Sample synchronization

The first exchange takes place at time zero. Exchanges continue at the selected
period and always include the stop time, even for a shorter final interval.

1. After the active region at each tick, the harness sends `ZAMS_COSIM <integer ps>`.
   Rust advances the analog circuit with the previous drives, collects crossings
   through that tick, and replies with the current receiver bits.
2. The harness assigns the reply to the sense bus with a blocking assignment
   and drains nonblocking assignments at the same simulation time. It samples the drive bus in the postponed region. If the mapped drives
   change 64 times at the sample time, the harness reports an error. On success it sends
   `ZAMS_COSIM <integer ps> <drive bits>`. Both buses are MSB first, with the
   first mapped port in the low bits. An empty direction uses the word `0`.
3. Rust applies the drive changes together, settles and seals the analog tick,
   writes the waveform row, and acknowledges with `0`. At the stop tick it
   closes the reply pipe and drains the remaining simulator output.

Combinational outputs respond to the current receiver values even at time zero.
A receiver transition caused by settling the new drives is logged at that tick
and delivered to SV at the next sample. Multiple crossings between exchanges
appear individually in the event log. A drive pulse entirely between samples
has no analog effect. A DUT active-region read on the sampling edge observes
the preceding reply. A nonblocking drive update on that edge is sampled at the
current exchange.

## Recordings and backends

`--wave-out FILE` (alias `--wave`) selects the XWF2 file (default `cosim.xwf2`). Each row
contains `time_s`, settled voltages `v(node)` for the rails and mapped pads, and
four-state `d(port)` or `d(port[bit])` columns. Their numeric values 0, 1, 2 and
3 encode 0, 1, X and Z respectively. Packed-bit labels use LSB-relative indices.
The usual `zams wave` commands can read these columns.

`--event-log FILE` selects the UTF-8 tab-separated event log (default
`cosim.events`). Each line records time, direction, port bit and logic value.
Time is an integer number of picoseconds in decimal followed by a dot and a
16-digit hexadecimal fractional part, in units of 2⁻⁶⁴ ps. The initial receiver
states, sampled drive changes and solver-localized receiver crossings contribute
to the printed `event_log_hash`, a 64-bit FNV-1a over the exact log bytes.

Icarus is the default (`iverilog -g2012` followed by `vvp -n`). Select Xezim
with `--sv-backend xezim`. Use `--sv-backend cmd --sv-bin PATH` to launch a
simulator wrapper directly. It receives the following argument vector and owns
the simulation's stdin, stdout and exit status.

```text
-s zams_cosim_harness DUT.sv HARNESS.sv
```

A wrapper can define `AMS_STDIN_FOPEN` to read replies through `/dev/stdin`.
Ordinary DUT stdout passes through. The command requires every scheduled frame
and a successful simulator exit before publishing the files. Both outputs require new paths. If a concurrent writer claims the event path after
the wave is published, the command reports the conflict and leaves the wave in place. Set `--threads`
to an analog solver worker budget from 1 through 20.
