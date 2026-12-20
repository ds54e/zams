# Celox co-simulation runner

`celox-cosim` runs zero-delay SystemVerilog and Veryl controllers with the
Celox 0.16.1 interpreter. This directory is an independent Rust workspace.
Run the following commands here so rustup selects the pinned toolchain.

```sh
cargo build --offline --locked
cargo test --offline --locked
cargo run --offline --locked -- --protocol
cargo run --offline --locked -- --emit-ports --lang sv --top Sar tests/hdl/sar.sv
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
are rejected. Preprocess SystemVerilog before passing files to the runner.
The runner rejects all backtick directives and macro invocations, including
`` `__FILE__ `` and `` `__LINE__ ``, because checkpoint hashes omit filenames.
Backticks inside comments, strings and escaped identifiers are allowed.

The [runner core](../zams-cosim-runner-core/README.md) defines the event
bridge, split samples and standalone command format. Bind packed digital
inputs and outputs of 1–64 bits. Every clock and asynchronous reset domain
must be driven by a scalar top-level input. Each delivery settles input
levels, applies coincident Celox edges together, then settles the outputs.
An asserted asynchronous reset fires on the first delivery even if the clock
stays low.
Initialize or reset state before sampling. Any X or Z bit in a sampled
output terminates the session, including a pre-delivery sample with `--split`.
An HDL `$finish` or `$stop` event aborts the session before the next DRIVE.

Standalone restore recompiles a fresh instance and replays the input levels,
checking every recorded DRIVE. The checkpoint identifies the interpreter,
ordered source contents, optional manifest, language, top and port layout.
Use deterministic RTL with all inputs supplied through the ports.
