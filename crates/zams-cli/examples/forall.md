# Exhaustive AMS boundary sampling

`zams forall` (also `symbolic-x`) runs a fresh SV controller for every
configuration, A2D tick policy and reachable ambiguous sample outcome. It
enumerates up to 16 configuration bits. Icarus compiles the controller once and starts a fresh simulation
for each assignment. Select Xezim with `--digital-backend xezim` or a wrapper
with `--digital-backend cmd --digital-bin PATH`. The wrapper receives the same arguments
and uses the same stdin/stdout convention as in [rerun](rerun.md).

This example samples a comparator that crosses at 10.75 ps. Run it from the workspace root.

```sh
cargo run --offline -p zams-cli --bin zams -- forall \
  --netlist crates/zams-cli/tests/forall/rounding.sp \
  --sv crates/zams-cli/tests/forall/rounding.sv \
  --rail vdd --inputs pin --output cmp --threshold 0.75 --bits 1
```

At the 10 ps sample, nearest gives 0 and floor gives 1. Both assignments and
both policies share one analog world. Each digital execution starts at time zero.
Use a deterministic controller with a top module named `top` and an instance
`ams_pins pins();`. The interface uses 1 ps ticks. The deck's `.tran` sets the
stop time. Pin zero drives the first `--inputs` node.

The controller must finish or run out of scheduled events. Reporting a
result leaves later checks active. A check after the `.tran` stop aborts
the exploration without an independence verdict. If the controller uses
a free-running clock, call `$finish` after the last check. A five-second
wait for the next SV boundary message or simulator output to close makes
the run inconclusive. Time spent computing analog replies is excluded.

| SV task | Effect |
| --- | --- |
| `pins.configuration(cfg)` | Read the same concrete 16-bit configuration throughout this run. The low `--bits` bits vary. |
| `pins.exchange(bus, cmp)` | Apply the concrete bus at the current tick and sample the comparator. |
| `pins.sample(bus, 1, por)` | Apply the bus and sample the optional POR channel configured with `--por NODE --por-window LOW,HIGH`. Channel 0 selects the comparator. |
| `pins.check(predicate)` | Record a startup or functional check and continue exploring both outcomes. |
| `pins.result(word)` | Report exactly one concrete result of up to 64 bits per execution. |

For a POR voltage relative to a moving reference, use `--por 'V(rail,ref)'`.
The bare name `rail` and `v(rail)` both measure against ground.

To model a comparator aperture, add `--window LOW,HIGH`. The two threshold
guards bound the aperture. When they disagree, the supervisor returns 0 in one
execution and 1 in another. Store and reuse the returned bit for fanout of one
latch. Call the sample task twice for two independently capturing latches.
An X or Z on the outgoing bus, in a check or in the result is an execution error.

A sample first applies the drive at its integer tick. With the pins held, it
includes physical publications strictly before tick + 0.5 for nearest or tick + 1
for floor. The simulation stop clips both intervals. A feedback drive at the same
tick restores the electrical state at that tick. The cache keys each child
by the full ordered, timed settle batch below its parent. Digital configuration,
choice path and tick policy live outside that key.

CSV gives the assignment, tick policy, ordered aperture choices, analog world
ID, result and failed-check count. An analog world is a distinct complete
timed input history for this circuit. `--independent-mask 0xfc0` compares the
upper six of twelve bits with the six trim bits held fixed. The verdict compares
the timed drive history, result and check observations for every choice path,
under each policy, and compares policies at each fixed configuration.
The summary gives both contributions to the overall independence verdict. Dependence and failed checks produce witnesses
on stderr. Inspect `independent` and `failing_executions` for the two verdicts.
A completed exploration exits successfully. Exceeding `--max-worlds` (default
1024 for the experiment) or `--max-forks` (default 1023 binary splits per
assignment and policy) exits with an inconclusive error.

## Reproduce the acceptance gates

```sh
cargo build --release --offline -p zams-cli
python3 crates/zams-cli/tests/forall/sar_gate.py \
  "${CARGO_TARGET_DIR:-target}/release/zams"
python3 crates/zams-cli/tests/forall/por_gate.py \
  "${CARGO_TARGET_DIR:-target}/release/zams" --bundle /path/to/archived/osdi
```

The 12-bit SAR gate checks every output code and the equivalence classes of timed
DAC drives against a separate brute-force conversion using the resistor DAC
transfer function. It exercises five clean RTL variants and five leaks, including
a timing-only leak and a digital-only leak. The POR gate ramps the PSP103
SAR supply from 0 to 1.2 V, samples two POR thresholds and completes a closed-loop
10-bit conversion on every branch. It checks the clean controller, split-latch
capture, premature clock release and an unreset trim that enables a shunt.
