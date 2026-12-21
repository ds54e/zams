# Veryl co-simulation runner

This independent workspace builds `veryl-cosim`, the executable that
`zams cosim --veryl` looks for. Run these commands from this directory
with the locked dependencies cached locally.

```sh
cargo build --offline --locked
cargo test --offline --locked
runner="${CARGO_TARGET_DIR:-target}/debug/veryl-cosim"
"$runner" --protocol
"$runner" --lang veryl --emit-ports --top Sar3 tests/rtl/sar.veryl
printf 'step\nstep rst_n=1 osc=1\nsave_state\nquit\n' |
  "$runner" -s PllDivider --stdio tests/rtl/divider.veryl
```

Pass the executable to Zams with `--digital-bin` if it is outside the
executable search path. The [runner core](../zams-cosim-runner-core/README.md)
defines the event, sampled, split, ADC and standalone protocols.

Use one Veryl 0.23 source file, a `Veryl.toml`, or its project directory.
A standalone file uses rising clocks and active-low asynchronous resets
for the abstract types. Project mode reads local sources and the project's
clock and reset defaults. Explicit port types take precedence. Use RTL
with packed inputs and outputs of 1–64 bits. External packages, simulator
components and testbench processes are unsupported.

Drive each clock and asynchronous reset through a scalar top-level input.
The runner rejects designs with scheduled derived clocks or resets and
event handlers it cannot trigger from those inputs. For internal clock or
reset domains, expose the triggers as inputs or use `--digital-backend celox`.

Veryl uses four-state simulation. The default, `--engine auto`, selects JIT
on Linux and Windows x86_64 and the interpreter elsewhere. Use
`--engine interp` to force interpretation or `--engine jit` to require JIT.
Each delivery settles the full
input vector, commits all clock and asynchronous reset events together,
then settles again. An asserted asynchronous reset also fires on the
first delivery. Initialize registers before sampling them. Any sampled X
or Z ends the session, including a pre-delivery sample with `--split`.

Standalone checkpoints record the complete deliveries and expected DRIVE
bits. Restore rebuilds the design, checks its identity against the source
contents and configuration, then replays and verifies every record.
