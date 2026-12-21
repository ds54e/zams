# Celox co-simulation runner

`celox-cosim` runs zero-delay SystemVerilog and Veryl controllers with the
Celox 0.16.1 native JIT or interpreter. The default, `--engine auto`, tries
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
printf 'step\nstep rst_n=1 clk=1\nsave_state\n' |
  cargo run --offline --locked -- --stdio --lang veryl -s Sar tests/hdl/sar.veryl
```

From the repository root, select Rust 1.100.1 explicitly. Rustup chooses
the toolchain before Cargo reads the manifest path.

```sh
RUSTUP_TOOLCHAIN=1.100.1 cargo test --manifest-path tools/zams-cosim-celox/Cargo.toml --offline --locked
```

Use `zams cosim --digital-backend celox --digital-bin PATH` with the built
`celox-cosim` executable. Pass source files in compilation order. A single
Veryl project directory or `Veryl.toml` loads local `.veryl` files from
`[build] sources` (the project root by default). A nonempty `source` takes
precedence. Files are sorted by path and deduplicated, skipping symlinks,
hidden directories and nested projects. Projects declaring dependencies
are rejected.

For SV and mixed designs, pass `-I DIR` or `--include-dir DIR` and
`-D NAME[=VALUE]` or `--define NAME[=VALUE]` as needed. A bare definition
expands to `1`. An ordered `-f FILE` may supply SV sources, `+incdir+` and
`+define+`. See [SV preprocessing](../../docs/cosim.md#preprocess-systemverilog-with-celox)
for search order and checkpoint identity.

For a [mixed hierarchy](../../docs/cosim.md#combine-spice-veryl-and-systemverilog),
pass each SV file with `--sv-source` and the Veryl files or project as
positional arguments. Either language can define the top.

The [runner core](../zams-cosim-runner-core/README.md) defines the event
bridge, split samples and standalone command format. Bind packed digital
inputs and outputs of 1–64 bits. Use scalar top-level triggers. Celox also
supports [derived clocks](../../docs/cosim.md#derived-clocks-and-restore)
reachable from those triggers. A data-only change to an internal clock
aborts the session before DRIVE. Each delivery settles input
levels, applies coincident Celox edges together, then settles the outputs.
An asserted asynchronous reset fires on the first delivery even if the clock
stays low.
Initialize or reset state before sampling. Any X or Z bit in a sampled
output terminates the session, including a pre-delivery sample with `--split`.
An HDL `$finish` or `$stop` event aborts the session before the next DRIVE.

Standalone restore recompiles a fresh instance and replays the input levels,
checking every recorded DRIVE. The checkpoint identifies the backend,
ordered source contents, optional manifest, language, top and port layout.
Use deterministic RTL with all inputs supplied through the ports.
