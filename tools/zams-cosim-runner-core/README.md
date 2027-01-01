# Zams co-simulation runner core

This standalone Rust workspace uses only the standard library. An HDL runner
implements `TypedBackend` and calls `run_stdio(load)`. The loader receives
`Design { lang, engine, top, sources, sv_sources, include_dirs, defines }` and returns a fresh deterministic instance.
The loader owns HDL compilation and source checks.

The included binary exercises the protocol with a built-in eight-bit rising-edge
register named `Dff` with active-low asynchronous reset. It takes no source files.
Run these commands from this directory.

```sh
cargo test --offline --locked
cargo run --offline --quiet -- --protocol
cargo run --offline --quiet -- --emit-ports --top Dff
```

For the [Sense/Drive exchange](../../docs/cosim.md#runner-protocol-and-backend-parity), read the [wire format](src/wire_v4.rs) and [handshake](src/bridge.rs).
Celox requires V4 for both SystemVerilog and Veryl. For the built-in register try `printf 'step rst_n=1 d=42 clk=1\nsave_state\nquit\n' | cargo run --offline --quiet -- -s Dff --standalone`.

## V4 stdio formats

The reference runner and `celox-cosim` default to `--wire-format hex`.
Keep that default with the Zams CLI. A host that supports [binary batches](src/wire_v4_batch.rs)
can launch the runner with `--stdio --wire-format binary-batch` and use
`BridgeV4::connect_with_format` with `WireFormat::BinaryBatch`. Both peers
select the format before startup. The layout and digest remain ASCII.

Use `send` for one Sense or `send_batch` for 1 to 128 increasing ticks.
Call `receive` once per tick. The runner matches the request's batch size
for ordinary Drives. With observation enabled, each observed Drive has
its own frame. Negotiated observation and snapshot messages use kind
`0x80` with the original V4 bytes inside the CRC envelope.

Use `--snapshot` for live save and restore. A `CheckpointV4` records only
boundary values. `BinaryFrameCodec::rollback` drops unsent ticks.
A failed mid-batch `push`, invalid extension, decode error or write failure
poisons the binary stream. Rollback cannot clear that error. Discard the
stream and call `reset` before reusing the codec on a fresh stream.

Run `cargo test --release --offline --locked --test v0430_m5_pipe_parity -- --nocapture`
to compare 5,000 mixed-signal ticks over OS pipes. The test requires bit-exact
replies and reports throughput without a speed threshold.
