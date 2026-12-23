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

For the [Sense/Drive exchange](../../docs/cosim.md#runner-protocol-and-backend-parity), read the [wire format](src/wire_v3.rs) and [handshake](src/bridge.rs).
Celox and Veryl require V3. For the built-in register try `printf 'step rst_n=1 d=42 clk=1\nsave_state\nquit\n' | cargo run --offline --quiet -- -s Dff --standalone`.
