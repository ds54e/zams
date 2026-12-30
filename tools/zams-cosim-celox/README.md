# Celox co-simulation runner

`celox-cosim` runs zero-delay SystemVerilog and Veryl controllers with the
Celox 0.19.0 native JIT or interpreter. The default, `--engine auto`, tries
native execution on supported targets and reports a build failure on stderr
before retrying with the interpreter. See the
[engine options](../../docs/cosim.md#choose-an-execution-engine) for target
support and `--engine interp|jit|auto`. This directory is an independent Rust workspace.
Run the following commands here so rustup selects the pinned toolchain.

```sh
cargo build --offline --locked
cargo test --offline --locked
cargo run --offline --locked -- --protocol
cargo run --offline --locked -- --emit-ports --lang sv --top Sar tests/hdl/sar.sv
cargo run --offline --locked -- --emit-ports --lang mixed --top VerylTop \
  --sv-source tests/hdl/child.sv tests/hdl/mixed.veryl
```

Select `zams cosim --digital-backend celox --digital-bin PATH`. See [SV preprocessing](../../docs/cosim.md#preprocess-systemverilog-with-celox), [mixed hierarchy](../../docs/cosim.md#combine-spice-veryl-and-systemverilog) and [derived clocks](../../docs/cosim.md#derived-clocks-and-restore).
The [runner core](../zams-cosim-runner-core/README.md) implements the [V4 transport](../../docs/cosim.md#runner-protocol-and-backend-parity). Use `--standalone` for interactive debugging.

Celox uses the wire’s aval and bval polarity for both frontends. Four-state inputs accept X/Z, including scalar clocks and asynchronous resets. Two-state inputs require known values.

During V4 co-simulation, `$time` and `$stime` read the host exchange time.
The runner rounds each exchange to the design’s global time precision before
Celox converts it to the calling scope’s time unit. Exchanges remain host-scheduled.
